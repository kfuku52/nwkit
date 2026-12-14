# cython: language_level=3, wraparound=False
"""Checked NumPy buffer boundary for native RADTE subtree classes."""

cimport cython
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


cdef extern from "site_pruning.hpp" namespace "nwkit":
    cdef cppclass Workspace:
        pass
    cdef cppclass SiteBlock:
        SiteBlock(const Py_ssize_t*, Py_ssize_t, const uint64_t*, Py_ssize_t,
                  Py_ssize_t, Py_ssize_t, Gemm) except + nogil
        size_t size() noexcept nogil
        void evaluate(const double*, const double*, const Py_ssize_t*, Py_ssize_t,
                      const double*, double*, const double*, double*, Workspace&, bint) except + nogil


cdef class _Forward:
    cdef Workspace workspace
    cdef object owner


cdef class PatternBlock:
    cdef SiteBlock* block
    cdef Py_ssize_t sites, states, edges

    def __cinit__(self, const Py_ssize_t[:, ::1] order, const uint64_t[:, ::1] masks,
                  Py_ssize_t states):
        self.edges = order.shape[0] - 1
        self.states = states
        self.sites = masks.shape[1]
        if self.edges < 2 or order.shape[1] != 3 or not masks.shape[0] or not self.sites:
            raise ValueError("Invalid sequence topology or empty alignment.")
        with nogil:
            self.block = new SiteBlock(&order[0,0], self.edges+1, &masks[0,0],
                                       masks.shape[0], self.sites, states, project)

    def __dealloc__(self):
        del self.block

    @property
    def classes(self):
        return self.block.size()

    def evaluate(self, const double[:, :, ::1] transitions,
                 const Py_ssize_t[::1] slots, const double[::1] pi, double[::1] logp,
                 const double[:, :, ::1] derivatives=None, const double[::1] mass=None,
                 double[::1] gradient=None, _Forward saved=None):
        cdef bint reuse = saved is not None
        if reuse:
            if saved.owner is not self or derivatives is None:
                raise ValueError("Invalid or already consumed forward pass.")
            saved.owner = None
        else:
            saved = _Forward()
            saved.owner = self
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
        with nogil:
            self.block.evaluate(&transitions[0,0,0], dp, &slots[0], count,
                                &pi[0], &logp[0], weights, score, saved.workspace, reuse)
        if derivatives is None:
            return saved


@cython.boundscheck(False)
def transition_tables(const double[:, ::1] left, const double[:, ::1] right,
                      const double[:, ::1] factors, bint derivative):
    """Build transposed tables with one reusable eigenvector scratch matrix."""
    import numpy as np
    cdef int n = left.shape[0]
    cdef Py_ssize_t i, j, k
    cdef char trans = 84
    cdef double one = 1., zero = 0.
    if (n not in (4, 20, 61) or left.shape[1] != n or right.shape[0] != n
            or right.shape[1] != n or factors.shape[1] != n):
        raise ValueError("Incompatible sequence eigenbasis.")
    result = np.empty((factors.shape[0], n, n))
    cdef double[:, :, ::1] matrices = result
    cdef double scaled[61 * 61]
    with nogil:
        for k in range(factors.shape[0]):
            for i in range(n):
                for j in range(n):
                    scaled[i*n+j] = left[i,j] * factors[k,j]
            dgemm(&trans, &trans, &n, &n, &n, &one, scaled, &n,
                  <double*>&right[0,0], &n, &zero, &matrices[k,0,0], &n)
            if not derivative:
                for i in range(n):
                    matrices[k,i,i] += 1.
                    for j in range(n):
                        matrices[k,i,j] = max(matrices[k,i,j], 0.)
    return result
