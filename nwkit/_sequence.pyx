# cython: language_level=3, wraparound=False
"""Checked NumPy buffer boundary for native RADTE subtree classes."""

from libc.math cimport exp, fabs
from libc.stdint cimport uint64_t
from scipy.linalg.cython_blas cimport dgemm


ctypedef void (*Gemm)(int, int, int, const double*, const double*, double*) noexcept nogil


cdef void project(int n, int sites, int transpose, const double* table,
                  const double* source, double* target) noexcept nogil:
    cdef char trans = 84 if transpose else 78
    cdef char no = 78
    cdef double one = 1., zero = 0.
    if transpose == 2:
        # Sum adjoint @ partial.T over all classes, adding to earlier blocks.
        dgemm(&no, &trans, &n, &n, &sites, &one, <double*>table, &n,
              <double*>source, &n, &one, target, &n)
        return
    dgemm(&trans, &no, &n, &sites, &n, &one, <double*>table, &n,
          <double*>source, &n, &zero, target, &n)


ctypedef void (*Tables)(int, size_t, const double*, const double*, const double*,
                         double*, int) noexcept nogil


ctypedef void (*Scores)(int, Py_ssize_t, double, const double*, const double*,
                         const double*, const double*, const double*, const double*, double*) noexcept nogil


ctypedef void (*Product)(int, int, int, int, const double*, const double*, double*) noexcept nogil


cdef extern from "site_pruning.hpp" namespace "nwkit":
    cdef cppclass CodonTask:
        Tables build
        Scores score
        Product product
        const double *left
        const double *right
        const double *lengths
        const double *eigen
        const double *directions
        const double *factors
        const double *powers
        const Py_ssize_t *steps
        double rate
        double *result
    cdef cppclass SequenceWorkers:
        SequenceWorkers(size_t) except + nogil
    void transition_batch(SequenceWorkers*, Tables, int, size_t, const double*, const double*,
                          const double*, double*, int) except + nogil
    void score_batch(SequenceWorkers*, Scores, int, size_t, double, const double*, const double*,
                     const double*, const double*, const double*, const double*, double*) except + nogil
    void double_edges(SequenceWorkers*, Gemm, int, Py_ssize_t, const Py_ssize_t*,
                      const double*, const double*, double*) except + nogil
    cdef cppclass Workspace:
        void swap(Workspace&) noexcept
    cdef cppclass SiteBlock:
        SiteBlock(const Py_ssize_t*, Py_ssize_t, const uint64_t*, Py_ssize_t,
                  Py_ssize_t, Py_ssize_t, Gemm, size_t, size_t) except + nogil
        void codon_sweep(const CodonTask&, const double*, double*, const double*, Workspace&,
                         SequenceWorkers*, double*) except + nogil
        size_t checkpoint_size() noexcept nogil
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
                  Py_ssize_t states, size_t lanes=1, size_t tile_rows=0):
        self.edges = order.shape[0] - 1
        self.states = states
        self.sites = masks.shape[1]
        if self.edges < 2 or order.shape[1] != 3 or not masks.shape[0] or not self.sites:
            raise ValueError("Invalid sequence topology or empty alignment.")
        with nogil:
            self.block = new SiteBlock(&order[0,0], self.edges+1, &masks[0,0],
                                       masks.shape[0], self.sites, states, project, lanes, tile_rows)

    def __dealloc__(self):
        del self.block

    @property
    def classes(self):
        return self.block.size()

    @property
    def checkpoint_size(self):
        return self.block.checkpoint_size()

    @property
    def live_rows(self):
        return self.block.live_rows()

    def evaluate(self, const double[:, :, ::1] transitions,
                 const Py_ssize_t[::1] slots, const double[::1] pi, double[::1] logp,
                 const double[:, :, ::1] derivatives=None, const double[::1] mass=None,
                 double[::1] gradient=None, _Forward saved=None,
                 SubtreeWorkers workers=None, PruningScratch scratch=None,
                 bint save=False, double[:, :, ::1] matrix_gradient=None):
        cdef SequenceWorkers *team = NULL
        if workers is not None:
            team = workers.team
        cdef bint reuse = saved is not None
        cdef Workspace *workspace
        if scratch is not None and scratch.busy:
            raise ValueError("Scratch must be idle.")
        if reuse:
            workspace = &saved.workspace
            if saved.owner is not self or (derivatives is None and matrix_gradient is None):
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
        if matrix_gradient is not None:
            if (self.states < 60 or derivatives is not None or gradient is not None
                    or mass is None or mass.shape[0] != self.sites
                    or matrix_gradient.shape[0] != self.edges
                    or matrix_gradient.shape[1] != self.states
                    or matrix_gradient.shape[2] != self.states):
                raise ValueError("Incompatible codon matrix gradient buffers.")
            weights = &mass[0]
            score = &matrix_gradient[0,0,0]
        elif derivatives is not None:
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
        if weights == NULL and scratch is not None and save:
            saved = _Forward()
            saved.owner = self
            saved.workspace.swap(scratch.workspace)
        if weights == NULL:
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


def double_transitions(const double[:, :, ::1] base, const Py_ssize_t[::1] steps,
                       const double[:, :, ::1] adjoint=None, SubtreeWorkers workers=None):
    """Square each transposed transition or propagate its adjoint backward."""
    import numpy as np
    cdef Py_ssize_t n = base.shape[1], count = base.shape[0], i
    cdef SequenceWorkers *team = NULL
    cdef const double *adj = NULL
    if workers is not None:
        team = workers.team
    if (n < 1 or n > 63 or not count or base.shape[2] != n or steps.shape[0] != count):
        raise ValueError("Incompatible transition buffers.")
    if adjoint is not None:
        if adjoint.shape[0] != count or adjoint.shape[1] != n or adjoint.shape[2] != n:
            raise ValueError("Incompatible transition adjoints.")
        adj = &adjoint[0,0,0]
    for i in range(count):
        if steps[i] < 0 or steps[i] > 41:
            raise ValueError("Invalid transition doubling count.")
    result = np.empty((count, n, n))
    cdef double[:, :, ::1] output = result
    with nogil:
        double_edges(team, project, n, count, &steps[0], &base[0,0,0], adj, &output[0,0,0])
    return result


cdef void spectral_scores(int n, Py_ssize_t count, double rate, const double* lengths,
                          const double* adjoint, const double* left, const double* right,
                          const double* eigen, const double* directions,
                          double* scores) noexcept nogil:
    # Transition tables and their adjoints are column-major. Transform each
    # adjoint once to L.T @ G @ R.T and contract both generator directions.
    cdef char no = 78
    cdef double one = 1., zero = 0., t, length_score, kappa, omega, diff, z, w
    cdef double temp[63 * 63]
    cdef double h[63 * 63]
    cdef double e[63]
    cdef int i, j, a, b, size = n*n
    cdef Py_ssize_t edge
    for edge in range(count):
        dgemm(&no, &no, &n, &n, &n, &one, <double*>left, &n,
              <double*>adjoint, &n, &zero, temp, &n)
        dgemm(&no, &no, &n, &n, &n, &one, temp, &n,
              <double*>right, &n, &zero, h, &n)
        t = lengths[edge] * rate
        length_score = kappa = omega = 0.
        for i in range(n):
            e[i] = exp(t * eigen[i])
            a = i*n + i
            length_score += h[a] * e[i] * eigen[i]
            w = h[a] * e[i] * t
            kappa += w * directions[a]
            omega += w * directions[size+a]
            for j in range(i):
                diff = eigen[i] - eigen[j]
                z = diff * t
                if fabs(z) < 0.001:
                    # Divided difference via tanh(z/2)/(z/2), including
                    # exactly repeated eigenvalues and very short branches.
                    z *= z
                    w = 0.5*t*(e[i]+e[j])*(1. - z/12. + z*z/120.)
                else:
                    w = (e[i]-e[j])/diff
                a = i*n+j
                b = j*n+i
                kappa += w*(h[b]*directions[a] + h[a]*directions[b])
                omega += w*(h[b]*directions[size+a] + h[a]*directions[size+b])
        scores[0] = length_score * rate
        scores[1] = kappa
        scores[2] = omega
        scores += 3
        adjoint += size


def codon_scores(const double[:, :, ::1] adjoint, const double[::1] lengths,
                 double rate, const double[:, ::1] left, const double[:, ::1] right,
                 const double[::1] eigen, const double[:, :, ::1] directions,
                 SubtreeWorkers workers=None):
    """Return per-edge scores for length, log kappa and log omega."""
    import numpy as np
    cdef Py_ssize_t n = eigen.shape[0], count = lengths.shape[0]
    if (n < 60 or n > 63 or not count or adjoint.shape[0] != count
            or adjoint.shape[1] != n or adjoint.shape[2] != n
            or left.shape[0] != n or left.shape[1] != n
            or right.shape[0] != n or right.shape[1] != n
            or directions.shape[0] != 2 or directions.shape[1] != n
            or directions.shape[2] != n):
        raise ValueError("Incompatible codon score buffers.")
    result = np.empty((count, 3))
    cdef double[:, ::1] scores = result
    cdef SequenceWorkers *team = NULL
    if workers is not None:
        team = workers.team
    with nogil:
        score_batch(team, spectral_scores, n, count, rate, &lengths[0], &adjoint[0,0,0],
                    &left[0,0], &right[0,0], &eigen[0], &directions[0,0,0], &scores[0,0])
    return result


cdef void tile_product(int rows, int cols, int inner, int transposed, const double* a,
                       const double* b, double* output) noexcept nogil:
    cdef char trans = 84 if transposed else 78
    cdef char no = 78
    cdef int ld = inner if transposed else cols
    cdef double one = 1., zero = 0.
    dgemm(&trans, &no, &cols, &rows, &inner, &one, <double*>b, &ld,
          <double*>a, &inner, &zero, output, &cols)


def codon_sweep(PatternBlock block not None, const double[::1] pi, double[::1] logp,
                double[::1] checkpoints, PruningScratch scratch not None,
                SubtreeWorkers workers, const double[:, ::1] factors,
                const double[:, ::1] directions, const double[::1] mass=None,
                double[:, ::1] result=None, const double[::1] lengths=None,
                const double[:, ::1] left=None, const double[:, ::1] right=None,
                const double[::1] eigen=None, double rate=1.,
                const Py_ssize_t[::1] steps=None, const double[:, ::1] powers=None):
    """Run one rate class on bounded tree tiles. Reverse consumes the checkpoints."""
    cdef Py_ssize_t n = block.states, edges = block.edges, i
    cdef SequenceWorkers *team = NULL
    cdef const double *weights = NULL
    cdef CodonTask task
    if workers is not None:
        team = workers.team
    if (scratch.busy or n < 60 or pi.shape[0] != n or logp.shape[0] != block.sites
            or not checkpoints.shape[0] or <size_t>checkpoints.shape[0] < block.block.checkpoint_size()
            or factors.shape[0] != edges or directions.shape[1] != n*n):
        raise ValueError("Invalid tiled codon workspace.")
    if steps is None:
        if (lengths is None or left is None or right is None or eigen is None
                or factors.shape[1] != n or directions.shape[0] != 2 or lengths.shape[0] != edges
                or left.shape[0] != n or left.shape[1] != n or right.shape[0] != n
                or right.shape[1] != n or eigen.shape[0] != n):
            raise ValueError("Invalid tiled codon eigenbasis.")
        task.build = build_tables
        task.score = spectral_scores
        task.lengths = &lengths[0]
        task.rate = rate
        task.left = &left[0,0]
        task.right = &right[0,0]
        task.eigen = &eigen[0]
    else:
        if (powers is None or factors.shape[1] != 19 or directions.shape[0] != 76 or steps.shape[0] != edges
                or powers.shape[0] != 19 or powers.shape[1] != n*n):
            raise ValueError("Invalid tiled codon integrals.")
        for i in range(edges):
            if steps[i] < 0 or steps[i] > 41:
                raise ValueError("Invalid transition doubling count.")
        task.product = tile_product
        task.steps = &steps[0]
        task.powers = &powers[0,0]
    if mass is not None:
        if (result is None or mass.shape[0] != block.sites or result.shape[0] != edges
                or result.shape[1] != (3 if steps is None else 4)):
            raise ValueError("Invalid tiled codon result.")
        weights = &mass[0]
        task.result = &result[0,0]
    task.factors = &factors[0,0]
    task.directions = &directions[0,0]
    scratch.busy = True
    try:
        with nogil:
            block.block.codon_sweep(task, &pi[0], &logp[0], weights, scratch.workspace,
                                    team, &checkpoints[0])
    finally:
        scratch.busy = False


# Neighbor joining. D is stored below the diagonal and BioNJ variance above it.
# Each merge packs the final live slot into the retired slot. The caller owns
# this scratch matrix, so BioNJ needs no second square allocation.
cimport cython
from libc.math cimport INFINITY, isfinite


@cython.boundscheck(False)
@cython.cdivision(True)
def nj_steps(double[:, ::1] matrix, double[::1] totals, bint bionj):
    cdef Py_ssize_t m = matrix.shape[0]
    cdef Py_ssize_t i, j, a, b, c, last
    cdef double best, q, dij, left, right, lam, vij, va, vb, da, db, d, v
    cdef list merges = []
    cdef Py_ssize_t final_tip = m - 1
    if m < 3 or matrix.shape[1] != m or totals.shape[0] != m:
        raise ValueError("Invalid NJ scratch buffers")
    while m > 3:
        best = INFINITY
        a = b = -1
        with nogil:
            for i in range(1, m):
                # At four taxa complementary pairs have identical Q. Prefer
                # the pair excluding the final input taxon, as in BioNJ's
                # lower-triangle scan with the higher live label retained.
                if m == 4 and i == final_tip:
                    continue
                for j in range(i):
                    if m == 4 and j == final_tip:
                        continue
                    q = (m-2)*matrix[i,j] - (totals[i]+totals[j])
                    if q < best:
                        best, a, b = q, j, i
        if a < 0 or not isfinite(best):
            raise ValueError("Numerical overflow in neighbor joining")
        dij = matrix[b,a]
        left = (dij + (totals[a]-totals[b])/(m-2))*0.5
        right = dij-left
        vij = matrix[a,b]
        lam = 0.5
        if bionj and vij > 0:
            v = 0.
            for c in range(m):
                if c != a and c != b:
                    v += matrix[min(c,b),max(c,b)] - matrix[min(c,a),max(c,a)]
            lam = max(0., min(1., 0.5 + v / (2*(m-2)*vij)))
        totals[a] = 0
        for c in range(m):
            if c == a or c == b:
                continue
            da = matrix[max(a,c),min(a,c)]
            db = matrix[max(b,c),min(b,c)]
            d = lam*(da-left) + (1.-lam)*(db-right)
            if bionj:
                va = matrix[min(a,c),max(a,c)]
                vb = matrix[min(b,c),max(b,c)]
                matrix[min(a,c),max(a,c)] = lam*va+(1.-lam)*vb-lam*(1.-lam)*vij
            matrix[max(a,c),min(a,c)] = d
            totals[c] += d - (da+db)
            totals[a] += d
        last = m-1
        if final_tip == b:
            final_tip = a
        elif final_tip == last:
            final_tip = b
        if b != last:
            for c in range(last):
                if c != b:
                    matrix[max(b,c),min(b,c)] = matrix[last,c]
                    if bionj:
                        matrix[min(b,c),max(b,c)] = matrix[c,last]
            totals[b] = totals[last]
        merges.append((a,b,left,right))
        m -= 1
    left = (matrix[1,0] + matrix[2,0] - matrix[2,1])*0.5
    return merges, (left, matrix[1,0]-left, matrix[2,0]-left)
