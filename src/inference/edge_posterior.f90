module tiago_edge_posterior
    !! Posterior of the transport parameters of an edge code given probe and
    !! point measurements, with shifts and gains of the probes and an error of
    !! the model. See docs/edge-probes.md.
    !!
    !! theta = (ln p/p_0, shift (dR, dZ) per probe, ln gain per probe and kind),
    !! the last two only where their standard deviation is positive.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_rng, only: rng_t, rng_normal
    use tiago_local_posterior, only: local_posterior_t
    use tiago_edge_provider, only: edge_provider_t, edge_sample_t, EDGE_NAME, &
        EDGE_QUANTITIES, E_NE, E_TE, E_TI, E_FLOW, E_PHI
    use tiago_edge_probe_signal, only: edge_probe_signal
    implicit none
    private

    integer, parameter, public :: K_DENSITY = 1, K_TE = 2, K_TI = 3, K_CURRENT = 4, &
        K_MACH = 5, K_POTENTIAL = 6, K_FLOATING = 7
    integer, parameter, public :: EDGE_KINDS = 7
    character(len=10), parameter, public :: edge_kind(EDGE_KINDS) = [character(len=10) :: &
        'density', 'te', 'ti', 'current', 'mach', 'potential', 'floating']
    real(dp), parameter :: pi = acos(-1.0_dp)
    !> CODATA 2022: elementary charge [C], electron mass and atomic mass unit [kg].
    real(dp), parameter :: charge = 1.602176634e-19_dp, electron_mass = 9.1093837139e-31_dp, &
        unit_mass = 1.66053906892e-27_dp

    type, public :: edge_signal_t
        character(len=EDGE_NAME) :: probe = '', surface = ''
        integer :: kind = 0
        real(dp) :: x(3) = 0, value = 0, error = 0
    end type

    type, public :: edge_options_t
        !> Prior: value and standard deviation of the logarithm.
        real(dp), allocatable :: start(:), sd(:)
        real(dp) :: ion_mass_u = 2.01355321_dp
        real(dp) :: shift_sd = 0                     !! of a probe, in R and in Z [m]
        real(dp) :: gain_sd(EDGE_KINDS) = 0          !! of the logarithm
        !> Error of the model as share of the largest value of a probe and kind,
        !> correlated over this distance [m].
        real(dp) :: model_share = 0, correlation = 0
        !> Step in ln p of differences of plasmas, 0 for the derivatives of the provider.
        real(dp) :: difference = 0
    end type

    type, extends(local_posterior_t), public :: edge_posterior_t
        type(edge_provider_t) :: provider
        type(edge_options_t) :: options
        type(edge_signal_t), allocatable :: signals(:)
        integer :: np = 0, nt = 0                    !! parameters, all unknowns
        integer, allocatable :: shift_at(:), gain_at(:), group(:)   !! per signal, 0 if none
        real(dp), allocatable :: sd(:)               !! prior of all unknowns
        real(dp), allocatable :: factor(:, :)        !! Cholesky factor of the errors
    contains
        procedure :: setup
        procedure :: signal_values
        procedure :: predictive
        procedure :: residual
        procedure :: jacobian
        procedure :: n_residuals
        procedure :: log_normalization
        procedure :: proper_prior
        procedure :: draw_prior
    end type

contains

    subroutine setup(self, names, command, run_dir, signals, options, message)
        class(edge_posterior_t), intent(inout) :: self
        character(len=*), intent(in) :: names(:), command, run_dir
        type(edge_signal_t), intent(in) :: signals(:)
        type(edge_options_t), intent(in) :: options
        character(len=:), allocatable, intent(out) :: message
        real(dp) :: x(3, size(signals)), top
        character(len=EDGE_NAME) :: surface(size(signals))
        integer :: m, i, j, info
        external :: dpotrf
        m = size(signals); message = ''
        self%signals = signals; self%options = options; self%np = size(names)
        if (m < 1 .or. self%np < 1) message = 'no signals or no parameters'
        if (size(options%start) /= self%np .or. size(options%sd) /= self%np) &
            message = 'every parameter needs a start and a standard deviation'
        if (message /= '') return
        if (any([(names(i) == names(:i - 1), i=1, self%np)])) message = 'parameter twice'
        if (.not. all(options%start > 0) .or. .not. all(options%sd > 0)) &
            message = 'start values and standard deviations are not positive'
        if (any(signals%kind < 1 .or. signals%kind > EDGE_KINDS)) message = 'unknown kind of signal'
        if (.not. all(signals%error > 0) .or. .not. all(ieee_is_finite(signals%value))) &
            message = 'signals need a finite value and a positive error'
        if (min(options%shift_sd, minval(options%gain_sd), options%model_share, &
            options%correlation, options%difference) < 0) message = 'negative option'
        if (message /= '') return

        allocate (self%shift_at(m), self%gain_at(m), self%group(m), source=0)
        self%nt = self%np; self%sd = options%sd
        do i = 1, m
            x(:, i) = signals(i)%x; surface(i) = signals(i)%surface
            j = findloc(signals(:i - 1)%probe == signals(i)%probe .and. &
                signals(:i - 1)%kind == signals(i)%kind, .true., 1)
            self%group(i) = i
            if (j > 0) self%group(i) = self%group(j)
            if (options%gain_sd(signals(i)%kind) > 0) then
                if (j > 0) then
                    self%gain_at(i) = self%gain_at(j)
                else
                    self%nt = self%nt + 1; self%gain_at(i) = self%nt
                    self%sd = [self%sd, options%gain_sd(signals(i)%kind)]
                end if
            end if
            if (.not. options%shift_sd > 0) cycle
            j = findloc(signals(:i - 1)%probe == signals(i)%probe, .true., 1)
            if (j > 0) then
                self%shift_at(i) = self%shift_at(j)
            else
                self%shift_at(i) = self%nt + 1; self%nt = self%nt + 2
                self%sd = [self%sd, options%shift_sd, options%shift_sd]
            end if
        end do

        allocate (self%factor(m, m), source=0.0_dp)
        do j = 1, m
            top = options%model_share*maxval(abs(signals%value), mask=self%group == self%group(j))
            do i = j, m
                if (self%group(i) /= self%group(j)) cycle
                if (i == j) self%factor(i, j) = signals(i)%error**2 + top**2
                if (i /= j .and. options%correlation > 0) self%factor(i, j) = top**2* &
                    exp(-distance(signals(i)%x, signals(j)%x)/options%correlation)
            end do
        end do
        call dpotrf('L', m, self%factor, m, info)
        if (info /= 0) then
            message = 'covariance of the errors is singular'
            return
        end if
        call self%provider%start(command, run_dir, names, x, surface)
    end subroutine setup

    pure real(dp) function distance(a, b)
        real(dp), intent(in) :: a(3), b(3)
        distance = sqrt(a(1)**2 + b(1)**2 - 2*a(1)*b(1)*cos(a(2) - b(2)) + (a(3) - b(3))**2)
    end function distance

    !> Signals for theta and, if present, their derivatives.
    subroutine signal_values(self, theta, y, ok, jac)
        class(edge_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: y(:)
        logical, intent(out) :: ok
        real(dp), intent(out), optional :: jac(:, :)
        type(edge_sample_t), allocatable :: s(:)
        real(dp) :: p(self%np), f, df(EDGE_QUANTITIES), gain, scale(EDGE_QUANTITIES), &
            shift(2), q(EDGE_QUANTITIES), beside(size(y), 2)
        logical, allocatable :: got(:)
        logical :: apart
        integer :: i, j, side
        y = 0; ok = .false.
        if (present(jac)) jac = 0
        p = self%options%start*exp(theta(:self%np))
        if (.not. all(ieee_is_finite(p))) return
        call self%provider%plasma(reshape(p, [self%np, 1]), s, got)
        if (.not. got(1)) return
        apart = present(jac) .and. self%options%difference > 0
        if (present(jac) .and. .not. apart .and. .not. s(1)%response) return
        do i = 1, size(y)
            gain = 1
            if (self%gain_at(i) > 0) gain = exp(theta(self%gain_at(i)))
            call moved(self, theta, s(1), i, q, scale, shift)
            call probe(self, i, q, f, df)
            y(i) = gain*f
            if (.not. present(jac)) cycle
            ! Of ln n and ln T the slope and the derivatives are constant over the shift.
            if (self%shift_at(i) > 0) jac(i, self%shift_at(i):self%shift_at(i) + 1) = &
                gain*matmul(s(1)%dx(:, :, i), df*scale)
            if (self%gain_at(i) > 0) jac(i, self%gain_at(i)) = y(i)
            if (.not. apart) jac(i, :self%np) = gain*matmul(s(1)%dp(:, :, i), df*scale)
        end do
        ok = all(ieee_is_finite(y))
        if (.not. (ok .and. apart)) return
        ! All plasmas in one call, which may calculate them side by side.
        call self%provider%plasma(reshape([((p*exp(merge(side*self%options%difference, 0.0_dp, &
            [(i == j, i=1, self%np)])), side=-1, 1, 2), j=1, self%np)], [self%np, 2*self%np]), &
            s, got)
        ok = all(got)
        if (.not. ok) return
        do j = 1, self%np
            do side = 1, 2
                do i = 1, size(y)
                    call moved(self, theta, s(2*j - 2 + side), i, q, scale, shift)
                    call probe(self, i, q, f, df)
                    beside(i, side) = f
                    if (self%gain_at(i) > 0) beside(i, side) = f*exp(theta(self%gain_at(i)))
                end do
            end do
            jac(:, j) = (beside(:, 2) - beside(:, 1))/(2*self%options%difference)
        end do
    end subroutine signal_values

    !> Plasma q where the shifted probe is. scale is dq/dq(at the nominal place).
    pure subroutine moved(self, theta, s, i, q, scale, shift)
        class(edge_posterior_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        type(edge_sample_t), intent(in) :: s
        integer, intent(in) :: i
        real(dp), intent(out) :: q(:), scale(:), shift(2)
        integer :: k
        shift = 0
        if (self%shift_at(i) > 0) shift = theta(self%shift_at(i):self%shift_at(i) + 1)
        q = s%q(:, i); scale = 1
        if (self%shift_at(i) == 0) return
        do k = 1, EDGE_QUANTITIES
            if (k <= E_TI) then
                scale(k) = exp(dot_product(s%dx(:, k, i), shift)/q(k))
                q(k) = q(k)*scale(k)
            else
                q(k) = q(k) + dot_product(s%dx(:, k, i), shift)
            end if
        end do
    end subroutine moved

    !> Signal i without its gain and its derivatives in the plasma q.
    pure subroutine probe(self, i, q, f, df)
        class(edge_posterior_t), intent(in) :: self
        integer, intent(in) :: i
        real(dp), intent(in) :: q(:)
        real(dp), intent(out) :: f, df(:)
        real(dp) :: v(3), dv(EDGE_QUANTITIES, 3), share
        integer :: at
        ! In front of a probe in the plasma the density falls to half on the way to the
        ! sheath, a plasma sampled at a wall is that at the sheath.
        share = merge(0.5_dp, 1.0_dp, self%signals(i)%surface == '')
        df = 0
        at = 0
        select case (self%signals(i)%kind)
        case (K_DENSITY); at = E_NE
        case (K_TE); at = E_TE
        case (K_TI); at = E_TI
        case (K_POTENTIAL); at = E_PHI
        end select
        if (at > 0) then
            f = q(at); df(at) = 1
            return
        end if
        call edge_probe_signal(q(E_NE), q(E_TE), q(E_TI), q(E_FLOW), q(E_PHI), share, charge, &
            self%options%ion_mass_u*unit_mass, electron_mass, pi, &
            v(1), dv(1, 1), dv(2, 1), dv(3, 1), dv(4, 1), dv(5, 1), &
            v(2), dv(1, 2), dv(2, 2), dv(3, 2), dv(4, 2), dv(5, 2), &
            v(3), dv(1, 3), dv(2, 3), dv(3, 3), dv(4, 3), dv(5, 3))
        select case (self%signals(i)%kind)
        case (K_CURRENT); at = 1
        case (K_MACH); at = 2
        case default; at = 3
        end select
        f = v(at); df = dv(:, at)
    end subroutine probe

    !> Signals at theta of a plasma whose parameters have the covariance spread, with the
    !> covariance of their distance to the measurements: parameters, probes and errors.
    subroutine predictive(self, theta, spread, y, cov, ok)
        class(edge_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:), spread(:, :)
        real(dp), intent(out) :: y(:), cov(:, :)
        logical, intent(out) :: ok
        real(dp) :: jac(size(y), self%nt), prior(self%nt, self%nt)
        integer :: i
        call self%signal_values(theta, y, ok, jac)
        if (.not. ok) return
        prior = 0
        do i = self%np + 1, self%nt
            prior(i, i) = self%sd(i)**2
        end do
        prior(:self%np, :self%np) = spread
        cov = matmul(jac, matmul(prior, transpose(jac)))
        cov = cov + matmul(lower(self%factor), transpose(lower(self%factor)))
    end subroutine predictive

    pure function lower(a) result(l)
        real(dp), intent(in) :: a(:, :)
        real(dp) :: l(size(a, 1), size(a, 2))
        integer :: j
        l = 0
        do j = 1, size(a, 2)
            l(j:, j) = a(j:, j)
        end do
    end function lower

    subroutine residual(self, theta, r, ok)
        class(edge_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        integer :: m
        external :: dtrsv
        m = size(self%signals); r = 0
        call self%signal_values(theta, r(:m), ok)
        if (.not. ok) return
        r(:m) = r(:m) - self%signals%value
        call dtrsv('L', 'N', 'N', m, self%factor, m, r, 1)
        r(m + 1:) = theta/self%sd
    end subroutine residual

    subroutine jacobian(self, theta, jac)
        class(edge_posterior_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: jac(:, :)
        real(dp) :: y(size(self%signals)), top(size(self%signals), self%nt)
        integer :: m, i
        logical :: ok
        external :: dtrsm
        m = size(self%signals)
        allocate (jac(m + self%nt, self%nt), source=0.0_dp)
        call self%signal_values(theta, y, ok, top)
        if (.not. ok) error stop 'edge posterior: provider without derivatives (see difference)'
        call dtrsm('L', 'L', 'N', 'N', m, self%nt, 1.0_dp, self%factor, m, top, m)
        jac(:m, :) = top
        do i = 1, self%nt
            jac(m + i, i) = 1/self%sd(i)
        end do
    end subroutine jacobian

    integer function n_residuals(self)
        class(edge_posterior_t), intent(in) :: self
        n_residuals = size(self%signals) + self%nt
    end function n_residuals

    real(dp) function log_normalization(self) result(c)
        class(edge_posterior_t), intent(in) :: self
        integer :: i
        c = -0.5_dp*self%n_residuals()*log(2*pi) - sum(log(self%sd)) - &
            sum([(log(self%factor(i, i)), i=1, size(self%signals))])
    end function log_normalization

    logical function proper_prior(self)
        class(edge_posterior_t), intent(in) :: self
        proper_prior = self%nt > 0
    end function proper_prior

    subroutine draw_prior(self, rng, theta, ok)
        class(edge_posterior_t), intent(in) :: self
        type(rng_t), intent(inout) :: rng
        real(dp), intent(out) :: theta(:)
        logical, intent(out) :: ok
        integer :: i
        ok = size(theta) == self%nt
        if (.not. ok) return
        do i = 1, size(theta)
            call rng_normal(rng, theta(i))
        end do
        theta = self%sd*theta
    end subroutine draw_prior
end module tiago_edge_posterior
