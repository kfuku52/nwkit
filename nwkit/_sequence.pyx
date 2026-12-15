# cython: language_level=3, wraparound=False
"""Checked NumPy buffer boundary for native RADTE subtree classes."""

from libc.stdint cimport uint64_t
from scipy.linalg.cython_blas cimport dgemm


ctypedef void (*Gemm)(int, int, int, const double*, const double*, double*) noexcept nogil


cdef void project(int n, int sites, int transpose, const double* table,
                  const double* source, double* target) noexcept nogil:
    cdef char trans = 84 if transpose else 78
    cdef char no = 78
    cdef double one = 1., zero = 0.
    dgemm(&trans, &no, &n, &sites, &n, &one, <double*>table, &n,
          <double*>source, &n, &zero, target, &n)


ctypedef void (*Tables)(int, size_t, const double*, const double*, const double*,
                         double*, int) noexcept nogil


cdef extern from "site_pruning.hpp" namespace "nwkit":
    cdef cppclass SequenceWorkers:
        SequenceWorkers(size_t) except + nogil
    void transition_batch(SequenceWorkers*, Tables, int, size_t, const double*, const double*,
                          const double*, double*, int) except + nogil
    cdef cppclass Workspace:
        void swap(Workspace&) noexcept
    cdef cppclass SiteBlock:
        SiteBlock(const Py_ssize_t*, Py_ssize_t, const uint64_t*, Py_ssize_t,
                  Py_ssize_t, Py_ssize_t, Gemm, size_t) except + nogil
        size_t size() noexcept nogil
        size_t live_rows() noexcept nogil
        void evaluate(const double*, const double*, const Py_ssize_t*, Py_ssize_t,
                      const double*, double*, const double*, double*, Workspace&, bint, SequenceWorkers*) except + nogil


cdef class SubtreeWorkers:
    cdef SequenceWorkers* team

    def __cinit__(self, size_t count):
        with nogil:
            self.team = new SequenceWorkers(count)

    def __dealloc__(self):
        del self.team


cdef class PruningScratch:
    """A reusable workspace for traversals with no pending forward pass."""
    cdef Workspace workspace
    cdef bint busy


cdef class _Forward:
    cdef Workspace workspace
    cdef object owner


cdef class PatternBlock:
    cdef SiteBlock* block
    cdef Py_ssize_t sites, states, edges

    def __cinit__(self, const Py_ssize_t[:, ::1] order, const uint64_t[:, ::1] masks,
                  Py_ssize_t states, size_t lanes=1):
        self.edges = order.shape[0] - 1
        self.states = states
        self.sites = masks.shape[1]
        if self.edges < 2 or order.shape[1] != 3 or not masks.shape[0] or not self.sites:
            raise ValueError("Invalid sequence topology or empty alignment.")
        with nogil:
            self.block = new SiteBlock(&order[0,0], self.edges+1, &masks[0,0],
                                       masks.shape[0], self.sites, states, project, lanes)

    def __dealloc__(self):
        del self.block

    @property
    def classes(self):
        return self.block.size()

    @property
    def live_rows(self):
        return self.block.live_rows()

    def evaluate(self, const double[:, :, ::1] transitions,
                 const Py_ssize_t[::1] slots, const double[::1] pi, double[::1] logp,
                 const double[:, :, ::1] derivatives=None, const double[::1] mass=None,
                 double[::1] gradient=None, _Forward saved=None,
                 SubtreeWorkers workers=None, PruningScratch scratch=None,
                 bint save=False):
        cdef SequenceWorkers *team = NULL
        if workers is not None:
            team = workers.team
        cdef bint reuse = saved is not None
        cdef Workspace *workspace
        if scratch is not None and scratch.busy:
            raise ValueError("Scratch must be idle.")
        if reuse:
            workspace = &saved.workspace
            if saved.owner is not self or derivatives is None:
                raise ValueError("Invalid or already consumed forward pass.")
            saved.owner = None
        elif scratch is not None:
            workspace = &scratch.workspace
        else:
            saved = _Forward()
            saved.owner = self
            workspace = &saved.workspace
        cdef const double *dp = NULL
        cdef const double *weights = NULL
        cdef double *score = NULL
        cdef Py_ssize_t count = transitions.shape[0]
        if (slots.shape[0] != self.edges or pi.shape[0] != self.states or
                logp.shape[0] != self.sites or transitions.shape[1] != self.states or
                transitions.shape[2] != self.states or not count):
            raise ValueError("Incompatible sequence block inputs.")
        if derivatives is not None:
            if (gradient is None or mass is None or mass.shape[0] != self.sites or
                    gradient.shape[0] != self.edges or derivatives.shape[0] != count or
                    derivatives.shape[1] != self.states or derivatives.shape[2] != self.states):
                raise ValueError("Incompatible sequence derivative buffers.")
            dp = &derivatives[0,0,0]
            weights = &mass[0]
            score = &gradient[0]
        if scratch is not None:
            scratch.busy = True
        try:
            with nogil:
                self.block.evaluate(&transitions[0,0,0], dp, &slots[0], count,
                                    &pi[0], &logp[0], weights, score, workspace[0], reuse, team)
        finally:
            if scratch is not None:
                scratch.busy = False
        # A pending forward pass exclusively owns its buffers, even if its
        # reverse pass runs on a different worker. Only recycle storage.
        if reuse and scratch is not None:
            scratch.workspace.swap(saved.workspace)
        if derivatives is None and scratch is not None and save:
            saved = _Forward()
            saved.owner = self
            saved.workspace.swap(scratch.workspace)
        if derivatives is None:
            return saved


cdef void build_tables(int n, size_t count, const double* left, const double* right,
                       const double* factors, double* output, int derivative) noexcept nogil:
    cdef int i, j
    cdef size_t k
    cdef char trans = 84
    cdef double one = 1., zero = 0.
    cdef double scaled[63 * 63]
    for k in range(count):
        for i in range(n):
            for j in range(n):
                scaled[i*n+j] = left[i*n+j] * factors[k*n+j]
        dgemm(&trans, &trans, &n, &n, &n, &one, scaled, &n,
              <double*>right, &n, &zero, output, &n)
        if not derivative:
            for i in range(n):
                output[i*n+i] += 1.
                for j in range(n):
                    output[i*n+j] = max(output[i*n+j], 0.)
        output += n*n


def transition_tables(const double[:, ::1] left, const double[:, ::1] right,
                      const double[:, ::1] factors, bint derivative, SubtreeWorkers workers=None):
    """Build transposed tables with one reusable eigenvector scratch matrix per lane."""
    import numpy as np
    cdef int n = left.shape[0]
    cdef SequenceWorkers *team = NULL
    if workers is not None:
        team = workers.team
    if (n not in (4, 20, 60, 61, 62, 63) or left.shape[1] != n or right.shape[0] != n
            or right.shape[1] != n or factors.shape[1] != n):
        raise ValueError("Incompatible sequence eigenbasis.")
    result = np.empty((factors.shape[0], n, n))
    cdef double[:, :, ::1] matrices = result
    if factors.shape[0]:
        with nogil:
            transition_batch(team, build_tables, n, factors.shape[0], &left[0,0], &right[0,0],
                             &factors[0,0], &matrices[0,0,0], derivative)
    return result
