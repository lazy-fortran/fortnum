module fortnum_tensor_bspline
    ! Tensor-product B-spline interpolation of data on a regular 2D or 3D grid.
    !
    ! The interpolant of odd degree p reproduces the data at every grid node.
    ! A periodic dimension with nodes x(1..n) and period L uses the knots
    ! x(i) + k L, so it carries n coefficients and a cyclic collocation matrix.
    ! A clamped dimension uses p+1 fold end knots and the interior nodes without
    ! the (p-1)/2 nodes next to each end (not-a-knot, de Boor, "A Practical
    ! Guide to Splines", 2001, chapter XIII), so it also carries n coefficients
    ! and reproduces polynomials of degree p. The coefficients solve the
    ! collocation systems dimension by dimension with banded LU and partial
    ! pivoting. A cyclic band becomes an ordinary band by ordering the unknowns
    ! 1, n, 2, n-1, ...
    !
    ! Evaluation returns the value, gradient and Hessian of every component by
    ! exact differentiation of the local polynomial (analytical): the Cox-de
    ! Boor recurrence per dimension with stored reciprocal knot differences,
    ! the derivatives from its last two levels, then a sum factorization over
    ! the (p+1)^d local coefficients. Outside a clamped dimension the end pieces
    ! are extended.
    !
    ! With local = J the spline is the local quasi-interpolant instead, for
    ! data with features that the grid does not resolve, such as a coil
    ! filament inside a field grid: the interpolant spreads their error over
    ! the whole grid, decaying only by about 0.27 (p = 3) or 0.43 (p = 5) per
    ! node, while a quasi-interpolant coefficient depends on 2J+1 nodes. The
    ! nodes must be uniform with spacing h. The knots are x(1) + k h, k integer,
    ! and the coefficient of the B-spline centred on node i is
    !   c_i = sum_{|j| <= J} a_j y_{i+j},
    ! with the symbol of a the Taylor polynomial of degree J of 1/b in
    ! z = sin^2(omega/2), b the symbol of the B-spline values at the nodes, so
    ! that a b = 1 + O(z^(J+1)): the quasi-interpolant reproduces the data at
    ! the nodes for polynomials of degree 2J+1 and is the B-spline series of
    ! every polynomial of degree p, for J >= (p-1)/2. Beyond the ends of a
    ! clamped axis the data are continued by the polynomial of degree p through
    ! the p+1 end nodes, which keeps that reproduction. The spline is
    ! C^(p-1) and converges as h^(p+1); as J grows its coefficients approach
    ! those of the interpolant.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR
    use fortnum_lapack_lu, only: fortnum_dgbtrf, fortnum_dgbtrs
    implicit none
    private

    public :: tensor_bspline_t
    public :: tensor_bspline_axis_t
    public :: tensor_bspline_init
    public :: tensor_bspline_eval
    public :: tensor_bspline_eval_grad
    public :: tensor_bspline_eval_hess

    ! Right-hand sides solved together per banded triangular sweep.
    integer, parameter :: SOLVE_CHUNK = 64
    ! Largest degree; the per-point basis tables have this fixed size.
    integer, parameter, public :: TENSOR_BSPLINE_MAX_DEGREE = 15
    ! smallest batch that eval_points spreads over a thread team
    integer, parameter :: parallel_points = 64
    integer, parameter :: MAX_DEGREE = TENSOR_BSPLINE_MAX_DEGREE
    ! largest stencil half-width of the quasi-interpolant
    integer, parameter :: MAX_HALF = 8
    ! Coefficient entries summed together in registers during evaluation.
    integer, parameter :: CHUNK = 6

    type :: tensor_bspline_axis_t
        integer  :: n = 0 ! grid nodes
        integer  :: nint = 0 ! node intervals: n-1 clamped, n periodic
        integer  :: qshift = 0 ! coefficient window start = span - qshift
        logical  :: periodic = .false.
        ! uniform knots through and beyond the nodes (quasi-interpolation)
        logical  :: local = .false.
        real(dp) :: period = 0.0_dp
        real(dp) :: inv_h = 0.0_dp ! intervals per unit length, search guess only
        real(dp), allocatable :: nodes(:) ! nodes(1:nint+1)
        real(dp), allocatable :: knots(:) ! knots(1-p:n+p+1) or knots(1:n+p+1)
        ! rinv(j(j-1)/2 + r, l) = 1/(knots(l+r) - knots(l+r-j)), 1 <= r <= j <= p
        real(dp), allocatable :: rinv(:, :)
    end type tensor_bspline_axis_t

    type :: tensor_bspline_t
        integer :: ndim = 0
        integer :: ncomp = 0
        integer :: degree = 0
        type(tensor_bspline_axis_t) :: axis(3)
        ! coef(component, q1, q2, q3): periodic axes repeat p wrapped
        ! coefficients so a window of p+1 never wraps during evaluation.
        real(dp), allocatable :: coef(:, :, :, :)
    end type tensor_bspline_t

    type :: band_lu_t
        integer :: n = 0, kl = 0, ku = 0, ldab = 0
        integer, allocatable :: pos(:) ! row/column position of unknown i
        integer, allocatable :: ipiv(:)
        real(dp), allocatable :: ab(:, :)
    end type band_lu_t

    interface tensor_bspline_init
        module procedure tensor_bspline_init_2d
        module procedure tensor_bspline_init_3d
    end interface tensor_bspline_init

contains

    ! y(component, i1, i2) is the data at (x1(i1), x2(i2)). period(d) is used
    ! where periodic(d); the periodic nodes cover [x(1), x(1)+period). local > 0
    ! is the stencil half-width J of the quasi-interpolant on uniform nodes.
    subroutine tensor_bspline_init_2d(self, x1, x2, y, degree, periodic, period, &
            status, local)
        type(tensor_bspline_t), intent(out) :: self
        real(dp), intent(in) :: x1(:), x2(:)
        real(dp), intent(in) :: y(:, :, :)
        integer, intent(in) :: degree
        logical, intent(in) :: periodic(2)
        real(dp), intent(in) :: period(2)
        type(fortnum_status_t), intent(out) :: status
        integer, intent(in), optional :: local

        real(dp), allocatable :: work(:, :, :, :)
        integer :: half

        half = 0
        if (present(local)) half = local
        if (size(y, 2) /= size(x1) .or. size(y, 3) /= size(x2)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: data shape /= (ncomp, n1, n2)")
            return
        end if
        allocate (work(size(y, 1), size(x1), size(x2), 1))
        work(:, :, :, 1) = y
        self%ndim = 2
        call setup_axis(self%axis(1), x1, degree, periodic(1), period(1), half, status)
        if (status%code /= FORTNUM_OK) return
        call setup_axis(self%axis(2), x2, degree, periodic(2), period(2), half, status)
        if (status%code /= FORTNUM_OK) return
        call build_coefficients(self, degree, half, work, status)
    end subroutine tensor_bspline_init_2d

    ! y(component, i1, i2, i3) is the data at (x1(i1), x2(i2), x3(i3)).
    subroutine tensor_bspline_init_3d(self, x1, x2, x3, y, degree, periodic, &
            period, status, local)
        type(tensor_bspline_t), intent(out) :: self
        real(dp), intent(in) :: x1(:), x2(:), x3(:)
        real(dp), intent(in) :: y(:, :, :, :)
        integer, intent(in) :: degree
        logical, intent(in) :: periodic(3)
        real(dp), intent(in) :: period(3)
        type(fortnum_status_t), intent(out) :: status
        integer, intent(in), optional :: local

        real(dp), allocatable :: work(:, :, :, :)
        integer :: half

        half = 0
        if (present(local)) half = local
        if (size(y, 2) /= size(x1) .or. size(y, 3) /= size(x2) .or. &
            size(y, 4) /= size(x3)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: data shape /= (ncomp, n1, n2, n3)")
            return
        end if
        work = y
        self%ndim = 3
        call setup_axis(self%axis(1), x1, degree, periodic(1), period(1), half, status)
        if (status%code /= FORTNUM_OK) return
        call setup_axis(self%axis(2), x2, degree, periodic(2), period(2), half, status)
        if (status%code /= FORTNUM_OK) return
        call setup_axis(self%axis(3), x3, degree, periodic(3), period(3), half, status)
        if (status%code /= FORTNUM_OK) return
        call build_coefficients(self, degree, half, work, status)
    end subroutine tensor_bspline_init_3d

    subroutine setup_axis(ax, x, p, periodic, period, half, status)
        type(tensor_bspline_axis_t), intent(out) :: ax
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: p
        logical, intent(in) :: periodic
        real(dp), intent(in) :: period
        integer, intent(in) :: half
        type(fortnum_status_t), intent(out) :: status

        integer :: n, m, i, j, q, l, r, lmin
        real(dp) :: h

        call status_set(status, FORTNUM_OK, "")
        n = size(x)
        if (p < 1 .or. mod(p, 2) /= 1 .or. p > MAX_DEGREE) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: degree must be odd, >= 1 and <= 15")
            return
        end if
        if (n < p + 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: each dimension needs at least degree+1 nodes")
            return
        end if
        do i = 2, n
            if (.not. (x(i) > x(i - 1))) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "tensor_bspline: nodes must be strictly increasing")
                return
            end if
        end do
        if (periodic) then
            if (.not. (period > x(n) - x(1))) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "tensor_bspline: period must exceed the node range")
                return
            end if
        end if

        m = (p - 1)/2
        if (half /= 0) then
            if (half < m .or. half > MAX_HALF) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "tensor_bspline: local must lie in [(degree-1)/2, 8]")
                return
            end if
            h = merge(period/n, (x(n) - x(1))/(n - 1), periodic)
            if (maxval(abs(x - x(1) - h*[(i - 1, i=1, n)])) > 1.0e-10_dp*n*h) then
                call status_set(status, FORTNUM_DOMAIN_ERROR, &
                    "tensor_bspline: local needs uniform nodes")
                return
            end if
        end if
        ax%n = n
        ax%periodic = periodic
        ax%local = half > 0
        if (periodic) then
            ax%period = period
            ax%nint = n
            ax%qshift = 0
            allocate (ax%nodes(n + 1), ax%knots(1 - p:n + p + 1))
            ax%nodes(1:n) = x
            ax%nodes(n + 1) = x(1) + period
            do j = 1 - p, n + p + 1
                q = modulo(j - 1, n)
                ax%knots(j) = x(q + 1) + real((j - 1 - q)/n, dp)*period
            end do
        else if (ax%local) then
            ! the n-1+p B-splines centred on the nodes 1-m .. n+m
            ax%nint = n - 1
            ax%qshift = 0
            allocate (ax%nodes(n), ax%knots(1 - p:n + p + 1))
            ax%nodes = x
            do j = 1 - p, n + p + 1
                ax%knots(j) = x(1) + (j - 1)*h
            end do
        else
            ax%nint = n - 1
            ax%qshift = p
            allocate (ax%nodes(n), ax%knots(1:n + p + 1))
            ax%nodes = x
            ax%knots(1:p + 1) = x(1)
            do q = 1, n - p - 1
                ax%knots(p + 1 + q) = x(1 + m + q)
            end do
            ax%knots(n + 1:n + p + 1) = x(n)
        end if
        ax%inv_h = real(ax%nint, dp)/(ax%nodes(ax%nint + 1) - ax%nodes(1))
        lmin = merge(1, p + 1, periodic .or. ax%local)
        allocate (ax%rinv(p*(p + 1)/2, lmin:n))
        do l = lmin, n
            do j = 1, p
                do r = 1, j
                    ax%rinv(j*(j - 1)/2 + r, l) = &
                        1.0_dp/(ax%knots(l + r) - ax%knots(l + r - j))
                end do
            end do
        end do
    end subroutine setup_axis

    ! Knot span l with knots(l) <= xr < knots(l+1), and the coordinate xr
    ! reduced into the base period of a periodic axis.
    pure subroutine locate(ax, p, x, l, xr)
        type(tensor_bspline_axis_t), intent(in) :: ax
        integer, intent(in) :: p
        real(dp), intent(in) :: x
        integer, intent(out) :: l
        real(dp), intent(out) :: xr

        integer :: i, lo, hi, mid
        real(dp) :: g

        xr = x
        if (ax%periodic) xr = x - ax%period*floor((x - ax%nodes(1))/ax%period)
        g = (xr - ax%nodes(1))*ax%inv_h
        g = max(0.0_dp, min(real(ax%nint - 1, dp), g))
        i = 1 + int(g)
        ! The guess is exact on uniform grids; otherwise bisect.
        if (.not. ((i == 1 .or. ax%nodes(i) <= xr) .and. &
                   (i == ax%nint .or. xr < ax%nodes(i + 1)))) then
            lo = 1
            hi = ax%nint + 1
            do while (hi - lo > 1)
                mid = (lo + hi)/2
                if (xr < ax%nodes(mid)) then
                    hi = mid
                else
                    lo = mid
                end if
            end do
            i = min(lo, ax%nint)
        end if
        if (ax%periodic .or. ax%local) then
            l = i
        else
            l = min(ax%n, p + 1 + max(0, i - 1 - (p - 1)/2))
        end if
    end subroutine locate

    subroutine build_coefficients(self, p, half, work, status)
        type(tensor_bspline_t), intent(inout) :: self
        integer, intent(in) :: p, half
        real(dp), allocatable, intent(inout) :: work(:, :, :, :)
        type(fortnum_status_t), intent(out) :: status

        type(band_lu_t) :: lu
        integer :: d, nc, n(3), lead, trail, mq(3), q1, q2, q3, i1, i2, i3

        nc = size(work, 1)
        if (nc < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: at least one data component is required")
            return
        end if
        call status_set(status, FORTNUM_OK, "")
        do d = 1, self%ndim
            n = [size(work, 2), size(work, 3), size(work, 4)]
            lead = nc*product(n(1:d - 1))
            trail = product(n(d + 1:3))
            if (half > 0) then
                call quasi_lines(self%axis(d), p, half, d, work)
                cycle
            end if
            call factor_axis(self%axis(d), p, lu, status)
            if (status%code /= FORTNUM_OK) return
            call solve_lines(lu, lead, n(d), trail, work)
        end do
        n = [size(work, 2), size(work, 3), size(work, 4)]

        self%ncomp = nc
        self%degree = p
        mq = 1
        do d = 1, self%ndim
            mq(d) = n(d)
            if (self%axis(d)%periodic) mq(d) = n(d) + p
        end do
        allocate (self%coef(nc, mq(1), mq(2), mq(3)))
        !$omp parallel do private(q1, q2, i1, i2, i3) schedule(static)
        do q3 = 1, mq(3)
            i3 = natural_index(self, 3, q3)
            do q2 = 1, mq(2)
                i2 = natural_index(self, 2, q2)
                do q1 = 1, mq(1)
                    i1 = natural_index(self, 1, q1)
                    self%coef(:, q1, q2, q3) = work(:, i1, i2, i3)
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine build_coefficients

    ! Coefficients c_i = sum_{|j| <= half} a_j y_{i+j} of the B-splines centred
    ! on the nodes along dimension d of work(component, i1, i2, i3): n of them
    ! on a periodic axis, n-1+p on a clamped one. There the half-width shrinks
    ! towards each end, to (p-1)/2 at the end node and beyond, so that the data
    ! are continued at most p-1 nodes past each end, by the polynomial of
    ! degree p through the p+1 end nodes: a continuation over more nodes has
    ! large weights and carries whatever the grid does not resolve there.
    subroutine quasi_lines(ax, p, half, d, work)
        type(tensor_bspline_axis_t), intent(in) :: ax
        integer, intent(in) :: p, half, d
        real(dp), allocatable, intent(inout) :: work(:, :, :, :)

        real(dp), allocatable :: c(:, :, :), y(:, :, :), ext(:, :)
        real(dp) :: a(-half:half, 0:half)
        integer :: m, n, nout, lead, trail, i, j, k, s, b, e, w, dims(4)

        m = (p - 1)/2
        dims = shape(work)
        n = dims(d + 1)
        lead = product(dims(1:d))
        trail = product(dims(d + 2:4))
        nout = merge(n, n - 1 + p, ax%periodic)
        a = 0.0_dp
        do w = m, half
            call quasi_stencil(p, w, a(-w:w, w))
        end do
        y = reshape(work, [lead, n, trail])
        ! ext(s, k): weight of end node s in the datum continued k nodes past
        ! the first (k <= e) or the last (k > e) node
        e = max(1, 2*m)
        allocate (ext(p + 1, 2*e))
        do k = 1, e
            do s = 1, p + 1
                ext(s, k) = lagrange(p, s, real(1 - k, dp))
                ext(s, e + k) = lagrange(p, s, real(p + 1 + k, dp))
            end do
        end do
        allocate (c(lead, nout, trail))
        !$omp parallel do private(i, j, k, w) schedule(static)
        do b = 1, trail
            do i = 1, nout
                w = half
                if (.not. ax%periodic) w = max(m, min(half, i - 1, nout - i))
                c(:, i, b) = 0.0_dp
                do j = -w, w
                    k = merge(i + j, i - m + j, ax%periodic)
                    c(:, i, b) = c(:, i, b) + a(j, w)*datum(k, b)
                end do
            end do
        end do
        !$omp end parallel do
        dims(d + 1) = nout
        work = reshape(c, dims)

    contains

        ! the datum at node k of line b: wrapped, given or continued
        pure function datum(k, b) result(v)
            integer, intent(in) :: k, b
            real(dp) :: v(lead)

            integer :: t

            if (ax%periodic) then
                v = y(:, modulo(k - 1, n) + 1, b)
            else if (k < 1) then
                v = 0.0_dp
                do t = 1, p + 1
                    v = v + ext(t, 1 - k)*y(:, t, b)
                end do
            else if (k > n) then
                v = 0.0_dp
                do t = 1, p + 1
                    v = v + ext(t, e + k - n)*y(:, n - p - 1 + t, b)
                end do
            else
                v = y(:, k, b)
            end if
        end function datum
    end subroutine quasi_lines

    ! Lagrange basis polynomial of node s among the nodes 1..p+1 at x.
    pure real(dp) function lagrange(p, s, x) result(v)
        integer, intent(in) :: p, s
        real(dp), intent(in) :: x

        integer :: t

        v = 1.0_dp
        do t = 1, p + 1
            if (t /= s) v = v*(x - t)/real(s - t, dp)
        end do
    end function lagrange

    ! Stencil a(-half:half) of the quasi-interpolant. The centred B-spline of
    ! degree p has the values beta_l at the nodes l and the symbol
    ! b = sum_l beta_l cos(l omega) = B(z), z = sin^2(omega/2), with
    ! cos(l omega) = T_l(1 - 2z). A(z), the Taylor polynomial of degree half
    ! of 1/B, gives the stencil through z = -(e^(i omega) - 2 + e^(-i omega))/4,
    ! so z^k is (-1/4)^k times the k-fold second difference [1, -2, 1].
    pure subroutine quasi_stencil(p, half, a)
        integer, intent(in) :: p, half
        real(dp), intent(out) :: a(-half:half)

        real(dp) :: beta(0:MAX_DEGREE), bz(0:MAX_DEGREE), az(0:MAX_HALF)
        real(dp) :: t0(0:MAX_DEGREE), t1(0:MAX_DEGREE), t2(0:MAX_DEGREE)
        real(dp) :: dk(-MAX_HALF:MAX_HALF), nxt(-MAX_HALF:MAX_HALF), fact
        integer :: m, l, k, i

        m = (p - 1)/2
        ! beta_l = sum_k (-1)^k C(p+1, k) ((p+1)/2 + l - k)_+^p / p!
        fact = 1.0_dp
        do k = 2, p
            fact = fact*k
        end do
        beta = 0.0_dp
        do l = 0, m
            do k = 0, p + 1
                if ((p + 1)/2 + l - k > 0) beta(l) = beta(l) + (-1)**k &
                    *binomial(p + 1, k)*real((p + 1)/2 + l - k, dp)**p/fact
            end do
        end do
        ! B(z) = beta_0 + 2 sum_l beta_l T_l(1 - 2z)
        bz = 0.0_dp
        bz(0) = beta(0)
        t0 = 0.0_dp
        t0(0) = 1.0_dp
        t1 = 0.0_dp
        t1(0) = 1.0_dp
        t1(1) = -2.0_dp
        do l = 1, m
            bz = bz + 2.0_dp*beta(l)*t1
            t2 = 2.0_dp*t1
            t2(1:) = t2(1:) - 4.0_dp*t1(:MAX_DEGREE - 1)
            t2 = t2 - t0
            t0 = t1
            t1 = t2
        end do
        az = 0.0_dp
        az(0) = 1.0_dp/bz(0)
        do k = 1, half
            az(k) = -sum([(bz(i)*az(k - i), i=1, min(k, MAX_DEGREE))])/bz(0)
        end do
        a = 0.0_dp
        dk = 0.0_dp
        dk(0) = 1.0_dp
        do k = 0, half
            a = a + az(k)*dk(-half:half)
            ! next power of -[1, -2, 1]/4
            nxt = 0.0_dp
            nxt(-MAX_HALF + 1:MAX_HALF - 1) = -0.25_dp*(dk(-MAX_HALF:MAX_HALF - 2) &
                - 2.0_dp*dk(-MAX_HALF + 1:MAX_HALF - 1) + dk(-MAX_HALF + 2:MAX_HALF))
            dk = nxt
        end do
    end subroutine quasi_stencil

    pure real(dp) function binomial(n, k) result(v)
        integer, intent(in) :: n, k

        integer :: i

        v = 1.0_dp
        do i = 1, k
            v = v*real(n - k + i, dp)/i
        end do
    end function binomial

    ! Unknown behind stored coefficient q. On a periodic axis the window of
    ! span l covers stored l..l+p and unknowns l-m..l+m+1 (mod n), m=(p-1)/2,
    ! which centres the cyclic band on the diagonal.
    pure integer function natural_index(self, d, q) result(i)
        type(tensor_bspline_t), intent(in) :: self
        integer, intent(in) :: d, q

        if (d > self%ndim) then
            i = 1
        else if (self%axis(d)%periodic) then
            i = modulo(q - (self%degree - 1)/2 - 1, self%axis(d)%n) + 1
        else
            i = q
        end if
    end function natural_index

    ! Collocation matrix A(i, j) = B_j(x_i) of one axis in band LU form.
    subroutine factor_axis(ax, p, lu, status)
        type(tensor_bspline_axis_t), intent(in) :: ax
        integer, intent(in) :: p
        type(band_lu_t), intent(inout) :: lu
        type(fortnum_status_t), intent(out) :: status

        real(dp), allocatable :: vals(:, :, :)
        integer, allocatable :: cols(:, :)
        real(dp) :: xr
        integer :: i, r, l, n, info, pr, pc

        call status_set(status, FORTNUM_OK, "")
        n = ax%n
        allocate (vals(0:2, 0:MAX_DEGREE, n), cols(0:p, n))
        lu%n = n
        if (allocated(lu%pos)) deallocate (lu%pos)
        if (allocated(lu%ipiv)) deallocate (lu%ipiv)
        if (allocated(lu%ab)) deallocate (lu%ab)
        allocate (lu%pos(n), lu%ipiv(n))
        do i = 1, n
            if (ax%periodic) then
                lu%pos(i) = merge(2*i - 1, 2*(n - i + 1), i <= (n + 1)/2)
            else
                lu%pos(i) = i
            end if
        end do

        lu%kl = 0
        lu%ku = 0
        do i = 1, n
            call locate(ax, p, ax%nodes(i), l, xr)
            call span_basis(p, 0, ax%knots(l - p + 1:l + p), ax%rinv(:, l), xr, &
                vals(:, :, i))
            do r = 0, p
                if (ax%periodic) then
                    cols(r, i) = modulo(l - (p - 1)/2 + r - 1, n) + 1
                else
                    cols(r, i) = l - p + r
                end if
                if (vals(0, r, i) /= 0.0_dp) then
                    lu%kl = max(lu%kl, lu%pos(i) - lu%pos(cols(r, i)))
                    lu%ku = max(lu%ku, lu%pos(cols(r, i)) - lu%pos(i))
                end if
            end do
        end do

        lu%ldab = 2*lu%kl + lu%ku + 1
        allocate (lu%ab(lu%ldab, n))
        lu%ab = 0.0_dp
        do i = 1, n
            pr = lu%pos(i)
            do r = 0, p
                if (vals(0, r, i) == 0.0_dp) cycle
                pc = lu%pos(cols(r, i))
                lu%ab(lu%kl + lu%ku + 1 + pr - pc, pc) = &
                    lu%ab(lu%kl + lu%ku + 1 + pr - pc, pc) + vals(0, r, i)
            end do
        end do
        call fortnum_dgbtrf(n, n, lu%kl, lu%ku, lu%ab, lu%ldab, lu%ipiv, info)
        if (info /= 0) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: singular collocation matrix")
        end if
    end subroutine factor_axis

    ! Solve A z = y along the middle index of c(lead, n, trail) for all lines.
    subroutine solve_lines(lu, lead, n, trail, c)
        type(band_lu_t), intent(in) :: lu
        integer, intent(in) :: lead, n, trail
        real(dp), intent(inout) :: c(lead, n, trail)

        real(dp), allocatable :: rhs(:, :)
        integer :: nchunk, task, b, a0, na, i, info

        nchunk = (lead + SOLVE_CHUNK - 1)/SOLVE_CHUNK
        !$omp parallel private(rhs, task, b, a0, na, i, info)
        allocate (rhs(n, min(lead, SOLVE_CHUNK)))
        !$omp do schedule(static)
        do task = 0, trail*nchunk - 1
            b = task/nchunk + 1
            a0 = mod(task, nchunk)*SOLVE_CHUNK + 1
            na = min(SOLVE_CHUNK, lead - a0 + 1)
            do i = 1, n
                rhs(lu%pos(i), 1:na) = c(a0:a0 + na - 1, i, b)
            end do
            call fortnum_dgbtrs('N', n, lu%kl, lu%ku, na, lu%ab, lu%ldab, lu%ipiv, &
                rhs, n, info)
            do i = 1, n
                c(a0:a0 + na - 1, i, b) = rhs(lu%pos(i), 1:na)
            end do
        end do
        !$omp end do
        deallocate (rhs)
        !$omp end parallel
    end subroutine solve_lines

    ! Values f(component, point) at x(dimension, point).
    subroutine tensor_bspline_eval(self, x, f, status)
        type(tensor_bspline_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        type(fortnum_status_t), intent(out) :: status

        call check_shapes(self, x, f, status)
        if (status%code /= FORTNUM_OK) return
        call eval_points(self, 0, x, f)
    end subroutine tensor_bspline_eval

    ! Values and gradients df(dimension, component, point).
    subroutine tensor_bspline_eval_grad(self, x, f, df, status)
        type(tensor_bspline_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp), intent(out) :: df(:, :, :)
        type(fortnum_status_t), intent(out) :: status

        call check_shapes(self, x, f, status)
        if (status%code /= FORTNUM_OK) return
        if (any(shape(df) /= [self%ndim, self%ncomp, size(x, 2)])) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: df shape /= (ndim, ncomp, npoints)")
            return
        end if
        call eval_points(self, 1, x, f, df)
    end subroutine tensor_bspline_eval_grad

    ! Values, gradients and Hessians d2f(dimension, dimension, component, point).
    subroutine tensor_bspline_eval_hess(self, x, f, df, d2f, status)
        type(tensor_bspline_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp), intent(out) :: df(:, :, :)
        real(dp), intent(out) :: d2f(:, :, :, :)
        type(fortnum_status_t), intent(out) :: status

        call check_shapes(self, x, f, status)
        if (status%code /= FORTNUM_OK) return
        if (any(shape(df) /= [self%ndim, self%ncomp, size(x, 2)])) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: df shape /= (ndim, ncomp, npoints)")
            return
        end if
        if (any(shape(d2f) /= [self%ndim, self%ndim, self%ncomp, size(x, 2)])) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: d2f shape /= (ndim, ndim, ncomp, npoints)")
            return
        end if
        call eval_points(self, 2, x, f, df, d2f)
    end subroutine tensor_bspline_eval_hess

    ! Scratch is allocated once per thread, never per point.
    subroutine eval_points(self, order, x, f, df, d2f)
        type(tensor_bspline_t), intent(in) :: self
        integer, intent(in) :: order
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp), intent(out), optional :: df(:, :, :)
        real(dp), intent(out), optional :: d2f(:, :, :, :)

        ! Position of the second derivative (a, b) in the evaluation table.
        integer, parameter :: h2(2, 2) = reshape([4, 5, 5, 6], [2, 2])
        integer, parameter :: h3(3, 3) = reshape([5, 6, 7, 6, 8, 9, 7, 9, 10], [3, 3])
        integer :: ip

        ! A thread team costs more than a few points, even one of a single
        ! thread under a false if clause, so small batches such as
        ! single-point calls from a tracing loop never enter the region.
        if (size(x, 2) < parallel_points) then
            call eval_range(1, size(x, 2))
        else
            !$omp parallel do schedule(static)
            do ip = 1, size(x, 2), parallel_points
                call eval_range(ip, min(ip + parallel_points - 1, size(x, 2)))
            end do
            !$omp end parallel do
        end if
    contains
        subroutine eval_range(first, last)
            integer, intent(in) :: first, last
            real(dp) :: v(self%ncomp, 10), work(6*self%ncomp*(self%degree + 1))
            integer :: ip, a, b

            do ip = first, last
                call eval_point(self, order, x(:, ip), v, work)
                f(:, ip) = v(:, 1)
                if (order < 1) cycle
                do a = 1, self%ndim
                    df(a, :, ip) = v(:, 1 + a)
                end do
                if (order < 2) cycle
                do b = 1, self%ndim
                    do a = 1, self%ndim
                        if (self%ndim == 2) then
                            d2f(a, b, :, ip) = v(:, h2(a, b))
                        else
                            d2f(a, b, :, ip) = v(:, h3(a, b))
                        end if
                    end do
                end do
            end do
        end subroutine eval_range
    end subroutine eval_points

    subroutine check_shapes(self, x, f, status)
        type(tensor_bspline_t), intent(in) :: self
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(in) :: f(:, :)
        type(fortnum_status_t), intent(out) :: status

        call status_set(status, FORTNUM_OK, "")
        if (.not. allocated(self%coef)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: not initialized")
            return
        end if
        if (size(x, 1) /= self%ndim) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: x shape /= (ndim, npoints)")
            return
        end if
        if (size(f, 1) /= self%ncomp .or. size(f, 2) /= size(x, 2)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "tensor_bspline: f shape /= (ncomp, npoints)")
        end if
    end subroutine check_shapes

    ! Derivative table v(component, k) up to total order `order`. 2D:
    ! k = 1 f, 2 f_1, 3 f_2, 4 f_11, 5 f_12, 6 f_22. 3D: k = 1 f, 2..4 f_a,
    ! 5 f_11, 6 f_12, 7 f_13, 8 f_22, 9 f_23, 10 f_33.
    subroutine eval_point(self, order, x, v, work)
        type(tensor_bspline_t), intent(in) :: self
        integer, intent(in) :: order
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: v(self%ncomp, 10)
        real(dp), intent(inout), contiguous :: work(:)

        integer :: len

        len = self%ncomp*(self%degree + 1)
        if (self%ndim == 3 .and. self%degree == 5 .and. self%ncomp == 2 .and. order == 1) then
            call grad_quintic_pair(self%axis(1), self%axis(2), self%axis(3), self%coef, &
                size(self%coef, 2), size(self%coef, 3), x, v)
        else if (self%ndim == 3) then
            call eval_point_3d(self%axis(1), self%axis(2), self%axis(3), &
                self%degree, self%ncomp, order, self%coef, size(self%coef, 2), &
                size(self%coef, 3), x, v, work(1:6*len))
        else
            call eval_point_2d(self%axis(1), self%axis(2), self%degree, &
                self%ncomp, order, self%coef, size(self%coef, 2), x, v, work(1:3*len))
        end if
    end subroutine eval_point

    pure subroutine axis_basis(ax, p, order, x, q0, b)
        type(tensor_bspline_axis_t), intent(in) :: ax
        integer, intent(in) :: p, order
        real(dp), intent(in) :: x
        integer, intent(out) :: q0
        real(dp), intent(out) :: b(0:2, 0:MAX_DEGREE)

        integer :: l
        real(dp) :: xr

        call locate(ax, p, x, l, xr)
        call span_basis(p, order, ax%knots(l - p + 1:l + p), ax%rinv(:, l), xr, b)
        q0 = l - ax%qshift
    end subroutine axis_basis

    ! The p+1 nonzero B-splines of degree p on span l and their first `order`
    ! derivatives, b(d, r) for B_{l-p+r}, from the Cox-de Boor recurrence
    ! (de Boor 2001, chapter X). tk = knots(l-p+1:l+p). Level j forms
    ! tmp_r = N_r^(j-1)/(t_{l+r} - t_{l+r-j}), and the derivative of a degree-j
    ! B-spline is j (tmp_{r-1} - tmp_r), so the last two levels give the first
    ! and second derivatives without another recurrence.
    pure subroutine span_basis(p, order, tk, rinv, x, b)
        integer, intent(in) :: p, order
        real(dp), intent(in) :: tk(2*p), rinv(p*(p + 1)/2), x
        real(dp), intent(out) :: b(0:2, 0:MAX_DEGREE)

        real(dp) :: nb(MAX_DEGREE + 1), left(MAX_DEGREE), right(MAX_DEGREE)
        real(dp) :: tp(0:MAX_DEGREE + 1), tq(0:MAX_DEGREE + 1)
        real(dp) :: saved, tmp
        integer :: j, r, k

        nb(1) = 1.0_dp
        tq(0) = 0.0_dp
        tq(1) = 0.0_dp
        k = 0
        do j = 1, p
            left(j) = x - tk(p + 1 - j)
            right(j) = tk(p + j) - x
            saved = 0.0_dp
            do r = 1, j
                tmp = nb(r)*rinv(k + r)
                tp(r) = tmp
                nb(r) = saved + right(r)*tmp
                saved = left(j - r + 1)*tmp
            end do
            nb(j + 1) = saved
            k = k + j
            if (j == p - 1) tq(1:j) = tp(1:j)
        end do
        tp(0) = 0.0_dp
        tp(p + 1) = 0.0_dp
        tq(p) = 0.0_dp
        tq(p + 1) = 0.0_dp
        b(0, 0:p) = nb(1:p + 1)
        if (order >= 1) then
            do r = 0, p
                b(1, r) = p*(tp(r) - tp(r + 1))
            end do
        end if
        if (order >= 2) then
            ! tq(r) becomes the derivative of N_r^(p-1) over its knot span.
            do r = p, 1, -1
                tq(r) = (p - 1)*(tq(r - 1) - tq(r))*rinv(p*(p - 1)/2 + r)
            end do
            tq(0) = 0.0_dp
            do r = 0, p
                b(2, r) = p*(tq(r) - tq(r + 1))
            end do
        end if
    end subroutine span_basis

    ! The coefficients of one window line along axis 1 are nc*(p+1) contiguous
    ! values. The kernels sum these lines with the axis 2 and 3 weights first,
    ! CHUNK entries at a time so the partial sums stay in registers, and
    ! contract axis 1 last.
    pure subroutine eval_point_2d(ax1, ax2, p, nc, order, cf, m1, x, v, u)
        type(tensor_bspline_axis_t), intent(in) :: ax1, ax2
        integer, intent(in) :: p, nc, order, m1
        real(dp), intent(in) :: cf(*)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: v(nc, 10)
        real(dp), intent(out) :: u(nc*(p + 1), 0:2)

        real(dp) :: b1(0:2, 0:MAX_DEGREE), b2(0:2, 0:MAX_DEGREE), uc(CHUNK, 0:2)
        integer :: q1, q2, k0, nk, len

        call axis_basis(ax1, p, order, x(1), q1, b1)
        call axis_basis(ax2, p, order, x(2), q2, b2)
        len = nc*(p + 1)
        do k0 = 0, len - 1, CHUNK
            nk = min(CHUNK, len - k0)
            call sum_lines(p, order, b2, cf, nc*((q1 - 1) + m1*(q2 - 1)) + k0, nc*m1, &
                nk, uc)
            u(k0 + 1:k0 + nk, 0:order) = uc(1:nk, 0:order)
        end do
        call reduce_axis1(p, nc, b1, 0, u(:, 0), v(:, 1))
        if (order >= 1) then
            call reduce_axis1(p, nc, b1, 1, u(:, 0), v(:, 2))
            call reduce_axis1(p, nc, b1, 0, u(:, 1), v(:, 3))
        end if
        if (order >= 2) then
            call reduce_axis1(p, nc, b1, 2, u(:, 0), v(:, 4))
            call reduce_axis1(p, nc, b1, 1, u(:, 1), v(:, 5))
            call reduce_axis1(p, nc, b1, 0, u(:, 2), v(:, 6))
        end if
    end subroutine eval_point_2d

    ! w(:, k): lines summed over axes 2 and 3 with derivative orders
    ! (a2, a3) = (0,0), (1,0), (0,1), (2,0), (1,1), (0,2) for k = 1..6.
    pure subroutine eval_point_3d(ax1, ax2, ax3, p, nc, order, cf, m1, m2, x, v, w)
        type(tensor_bspline_axis_t), intent(in) :: ax1, ax2, ax3
        integer, intent(in) :: p, nc, order, m1, m2
        real(dp), intent(in) :: cf(*)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: v(nc, 10)
        real(dp), intent(out) :: w(nc*(p + 1), 6)

        real(dp) :: b1(0:2, 0:MAX_DEGREE), b2(0:2, 0:MAX_DEGREE)
        real(dp) :: b3(0:2, 0:MAX_DEGREE)
        real(dp) :: uc(CHUNK, 0:2), wc(CHUNK, 6)
        integer :: q1, q2, q3, kk, k0, nk, len, nw, e, k

        call axis_basis(ax1, p, order, x(1), q1, b1)
        call axis_basis(ax2, p, order, x(2), q2, b2)
        call axis_basis(ax3, p, order, x(3), q3, b3)
        len = nc*(p + 1)
        nw = (order + 1)*(order + 2)/2
        do k0 = 0, len - 1, CHUNK
            nk = min(CHUNK, len - k0)
            do k = 1, nw
                do e = 1, CHUNK
                    wc(e, k) = 0.0_dp
                end do
            end do
            do kk = 0, p
                call sum_lines(p, order, b2, cf, &
                    nc*((q1 - 1) + m1*((q2 - 1) + m2*(q3 + kk - 1))) + k0, nc*m1, nk, uc)
                select case (order)
                case (0)
                    wc(:, 1) = wc(:, 1) + b3(0, kk)*uc(:, 0)
                case (1)
                    wc(:, 1) = wc(:, 1) + b3(0, kk)*uc(:, 0)
                    wc(:, 2) = wc(:, 2) + b3(0, kk)*uc(:, 1)
                    wc(:, 3) = wc(:, 3) + b3(1, kk)*uc(:, 0)
                case default
                    wc(:, 1) = wc(:, 1) + b3(0, kk)*uc(:, 0)
                    wc(:, 2) = wc(:, 2) + b3(0, kk)*uc(:, 1)
                    wc(:, 3) = wc(:, 3) + b3(1, kk)*uc(:, 0)
                    wc(:, 4) = wc(:, 4) + b3(0, kk)*uc(:, 2)
                    wc(:, 5) = wc(:, 5) + b3(1, kk)*uc(:, 1)
                    wc(:, 6) = wc(:, 6) + b3(2, kk)*uc(:, 0)
                end select
            end do
            do k = 1, nw
                do e = 1, nk
                    w(k0 + e, k) = wc(e, k)
                end do
            end do
        end do
        call reduce_axis1(p, nc, b1, 0, w(:, 1), v(:, 1))
        if (order >= 1) then
            call reduce_axis1(p, nc, b1, 1, w(:, 1), v(:, 2))
            call reduce_axis1(p, nc, b1, 0, w(:, 2), v(:, 3))
            call reduce_axis1(p, nc, b1, 0, w(:, 3), v(:, 4))
        end if
        if (order >= 2) then
            call reduce_axis1(p, nc, b1, 2, w(:, 1), v(:, 5))
            call reduce_axis1(p, nc, b1, 1, w(:, 2), v(:, 6))
            call reduce_axis1(p, nc, b1, 1, w(:, 3), v(:, 7))
            call reduce_axis1(p, nc, b1, 0, w(:, 4), v(:, 8))
            call reduce_axis1(p, nc, b1, 0, w(:, 5), v(:, 9))
            call reduce_axis1(p, nc, b1, 0, w(:, 6), v(:, 10))
        end if
    end subroutine eval_point_3d

    ! eval_point_3d for the gradient of a pair of quintic splines, the field of a
    ! tracing loop. Constant loop bounds let the compiler unroll the recurrence and
    ! keep the sums over lines of 12 entries in registers.
    pure subroutine grad_quintic_pair(ax1, ax2, ax3, cf, m1, m2, x, v)
        type(tensor_bspline_axis_t), intent(in) :: ax1, ax2, ax3
        integer, intent(in) :: m1, m2
        real(dp), intent(in) :: cf(2, m1, m2, *)
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: v(2, 4)

        real(dp) :: b1(6, 0:1), b2(6, 0:1), b3(6, 0:1)
        real(dp) :: a0(12), a1(12), w0(12), w1(12), w2(12)
        integer :: q1, q2, q3, i, j, k

        call quintic_basis(ax1, x(1), q1, b1)
        call quintic_basis(ax2, x(2), q2, b2)
        call quintic_basis(ax3, x(3), q3, b3)
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        do k = 1, 6
            call pair_lines(cf(1, q1, q2, q3 + k - 1), 2*m1, b2, a0, a1)
            do i = 1, 12
                w0(i) = w0(i) + b3(k, 0)*a0(i)
                w1(i) = w1(i) + b3(k, 0)*a1(i)
                w2(i) = w2(i) + b3(k, 1)*a0(i)
            end do
        end do
        do j = 1, 2
            v(j, :) = 0.0_dp
            do i = 1, 6
                v(j, 1) = v(j, 1) + b1(i, 0)*w0(2*i + j - 2)
                v(j, 2) = v(j, 2) + b1(i, 1)*w0(2*i + j - 2)
                v(j, 3) = v(j, 3) + b1(i, 0)*w1(2*i + j - 2)
                v(j, 4) = v(j, 4) + b1(i, 0)*w2(2*i + j - 2)
            end do
        end do
    end subroutine grad_quintic_pair

    ! Sums of 6 lines of 12 entries with the weights b(:, 0) and b(:, 1)
    pure subroutine pair_lines(c, stride, b, a0, a1)
        integer, intent(in) :: stride
        real(dp), intent(in) :: c(stride, 6), b(6, 0:1)
        real(dp), intent(out) :: a0(12), a1(12)

        integer :: i

        do i = 1, 12
            a0(i) = b(1, 0)*c(i, 1) + b(2, 0)*c(i, 2) + b(3, 0)*c(i, 3) &
                + b(4, 0)*c(i, 4) + b(5, 0)*c(i, 5) + b(6, 0)*c(i, 6)
            a1(i) = b(1, 1)*c(i, 1) + b(2, 1)*c(i, 2) + b(3, 1)*c(i, 3) &
                + b(4, 1)*c(i, 4) + b(5, 1)*c(i, 5) + b(6, 1)*c(i, 6)
        end do
    end subroutine pair_lines

    ! axis_basis for the degree 5 and the first derivative
    pure subroutine quintic_basis(ax, x, q0, b)
        type(tensor_bspline_axis_t), intent(in) :: ax
        real(dp), intent(in) :: x
        integer, intent(out) :: q0
        real(dp), intent(out) :: b(6, 0:1)

        integer :: l
        real(dp) :: xr

        call locate(ax, 5, x, l, xr)
        call quintic_span(ax%knots(l - 4), ax%rinv(1, l), xr, b)
        q0 = l - ax%qshift
    end subroutine quintic_basis

    ! span_basis for the degree 5 and the first derivative
    pure subroutine quintic_span(tk, rinv, x, b)
        real(dp), intent(in) :: tk(10), rinv(15), x
        real(dp), intent(out) :: b(6, 0:1)

        integer, parameter :: p = 5
        real(dp) :: n(6), tmp(5), saved
        integer :: j, r

        n(1) = 1.0_dp
        !GCC$ unroll 5
        do j = 1, p
            saved = 0.0_dp
            !GCC$ unroll 5
            do r = 1, j
                tmp(r) = n(r)*rinv(j*(j - 1)/2 + r)
                n(r) = saved + (tk(p + r) - x)*tmp(r)
                saved = (x - tk(p + r - j))*tmp(r)
            end do
            n(j + 1) = saved
        end do
        b(:, 0) = n
        b(1, 1) = -p*tmp(1)
        b(2:5, 1) = p*(tmp(1:4) - tmp(2:5))
        b(6, 1) = p*tmp(5)
    end subroutine quintic_span

    ! uc(e, a) = sum_j b(a, j) cf(base + j*stride + e) over the p+1 lines of
    ! one axis-2 window, for a = 0..order and the first nk <= CHUNK entries.
    ! Unused entries are zero.
    pure subroutine sum_lines(p, order, b, cf, base, stride, nk, uc)
        integer, intent(in) :: p, order, base, stride, nk
        real(dp), intent(in) :: b(0:2, 0:MAX_DEGREE)
        real(dp), intent(in) :: cf(*)
        real(dp), intent(out) :: uc(CHUNK, 0:2)

        real(dp) :: a0(CHUNK), a1(CHUNK), a2(CHUNK), c
        integer :: j, o, e

        do e = 1, CHUNK
            a0(e) = 0.0_dp
            a1(e) = 0.0_dp
            a2(e) = 0.0_dp
        end do
        if (nk == CHUNK) then
            ! Separate loops per order keep the accumulators in registers.
            select case (order)
            case (0)
                do j = 0, p
                    o = base + j*stride
                    do e = 1, CHUNK
                        a0(e) = a0(e) + b(0, j)*cf(o + e)
                    end do
                end do
            case (1)
                do j = 0, p
                    o = base + j*stride
                    do e = 1, CHUNK
                        a0(e) = a0(e) + b(0, j)*cf(o + e)
                        a1(e) = a1(e) + b(1, j)*cf(o + e)
                    end do
                end do
            case default
                do j = 0, p
                    o = base + j*stride
                    do e = 1, CHUNK
                        a0(e) = a0(e) + b(0, j)*cf(o + e)
                        a1(e) = a1(e) + b(1, j)*cf(o + e)
                        a2(e) = a2(e) + b(2, j)*cf(o + e)
                    end do
                end do
            end select
        else
            do j = 0, p
                o = base + j*stride
                do e = 1, nk
                    c = cf(o + e)
                    a0(e) = a0(e) + b(0, j)*c
                    if (order >= 1) a1(e) = a1(e) + b(1, j)*c
                    if (order >= 2) a2(e) = a2(e) + b(2, j)*c
                end do
            end do
        end if
        do e = 1, CHUNK
            uc(e, 0) = a0(e)
            uc(e, 1) = a1(e)
            uc(e, 2) = a2(e)
        end do
    end subroutine sum_lines

    ! out(c) = sum_i b(a, i) s(c, i): the axis-1 contraction of summed lines.
    pure subroutine reduce_axis1(p, nc, b, a, s, out)
        integer, intent(in) :: p, nc, a
        real(dp), intent(in) :: b(0:2, 0:MAX_DEGREE)
        real(dp), intent(in) :: s(nc, 0:p)
        real(dp), intent(out) :: out(nc)

        integer :: i

        out = b(a, 0)*s(:, 0)
        do i = 1, p
            out = out + b(a, i)*s(:, i)
        end do
    end subroutine reduce_axis1

end module fortnum_tensor_bspline
