module tiago_axisym_joint
    !! Joint posterior of an axisymmetric free-boundary equilibrium and the
    !! kinetic profiles (docs/axisymmetric-free-boundary.md). The latent vector
    !! is theta = [theta_fb, theta_prof], the parameters of
    !! tiago_axisym_free_boundary followed by the latents of
    !! tiago_profile_posterior. The residual stacks
    !!
    !!     free-boundary rows of the solved equilibrium (sensors, MSE, profile
    !!         rows, Gaussian priors),
    !!     profile-diagnostic rows sampled in the same equilibrium, with their
    !!         alignment, calibration and latent prior rows,
    !!     pressure rows (p_eq(psi_N) - p_kin(s(psi_N))) / sigma_p,
    !!     with flow latents, impurity Doppler velocities of
    !!         tiago_impurity_flow in the same equilibrium with T_i and
    !!         dln n_e/dpsi_N of the profiles, and the flow prior rows,
    !!
    !! where p_kin = e (n_e T_e + n_i T_i) of the profiles at the toroidal-flux
    !! label s of the solved equilibrium. Free-boundary columns of the Jacobian
    !! are central differences of re-solved equilibria, with the step control
    !! and the parallel provider processes of tiago_axisym_free_boundary.
    !! Profile columns are exact at the equilibrium of theta: the diagnostic
    !! VJPs of tiago_profile_posterior and the pressure VJP of the profiles.
    !! The flow latents follow the profile latents, whitened by their Gaussian
    !! prior, x = mean + sd theta, for the latents of tiago_impurity_flow with
    !! sd > 0; the others stay at their mean. Columns of the velocity rows for
    !! profile and flow latents are central differences at the fixed
    !! equilibrium.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_rng, only: rng_t, rng_normal
    use tiago_local_posterior, only: local_posterior_t
    use tiago_geqdsk_plasma, only: geqdsk_plasma_t
    use tiago_axisym_free_boundary, only: axisym_free_boundary_t, fd_points
    use tiago_profile_posterior, only: profile_posterior_t
    use tiago_impurity_flow, only: impurity_flow_t
    use tiago_kinetic_profiles, only: N_PROFILES, P_NE, P_TI
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)

    type, extends(local_posterior_t), public :: axisym_joint_t
        type(axisym_free_boundary_t) :: fb
        type(profile_posterior_t) :: pp
        !> Labels psi_N of the pressure rows and their sd [Pa].
        real(dp), allocatable :: p_psin(:), p_sigma(:)
        !> Impurity flow model (knots, charge, groups) and its velocity rows
        !> group, R, Z, l_R, l_phi, l_Z, value, sigma [m, m/s], one per row.
        type(impurity_flow_t) :: flow
        real(dp), allocatable :: v_obs(:, :)
        !> Prior mean and sd of every latent of tiago_impurity_flow, and the
        !> indices of the fitted ones (sd > 0).
        real(dp), allocatable :: flow_mean(:), flow_sd(:)
        integer, allocatable :: flow_free(:)
        !> Last Jacobian, reused at the same point.
        real(dp), allocatable :: jac_theta(:), jac_saved(:, :)
        real(dp) :: jac_step = 0, jac_tolerance = 0
    contains
        procedure :: residual => joint_residual
        procedure :: jacobian => joint_jacobian
        procedure :: n_residuals => joint_n_residuals
        procedure :: log_normalization => joint_log_normalization
        procedure :: proper_prior => joint_proper_prior
        procedure :: draw_prior => joint_draw_prior
        procedure :: n_fb => joint_n_fb
        procedure :: kinetic_pressure => joint_kinetic_pressure
        procedure :: rows_at => joint_rows_at
        procedure :: n_flow => joint_n_flow
        procedure :: flow_latents => joint_flow_latents
        procedure :: velocities => joint_velocities
    end type axisym_joint_t

contains

    integer function joint_n_fb(self)
        class(axisym_joint_t), intent(in) :: self
        joint_n_fb = size(self%fb%names)
    end function joint_n_fb

    integer function joint_n_residuals(self)
        class(axisym_joint_t), intent(in) :: self
        joint_n_residuals = self%fb%n_residuals() + self%pp%n_residuals() + size(self%p_psin)
        if (self%n_flow() > 0) joint_n_residuals = joint_n_residuals + size(self%v_obs, 1) + self%n_flow()
    end function joint_n_residuals

    integer function joint_n_flow(self)
        class(axisym_joint_t), intent(in) :: self
        joint_n_flow = 0
        if (allocated(self%flow_free)) joint_n_flow = size(self%flow_free)
    end function joint_n_flow

    function joint_flow_latents(self, theta) result(x)
        !! All latents of tiago_impurity_flow from the whitened flow latents.
        class(axisym_joint_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable :: x(:)
        x = self%flow_mean
        x(self%flow_free) = x(self%flow_free) + self%flow_sd(self%flow_free) * theta
    end function joint_flow_latents

    subroutine joint_velocities(self, z, x, eq, v)
        !! Model velocities v . l + offset of the rows of v_obs in eq, with the
        !! profile latents z and the flow latents x of tiago_impurity_flow.
        !! Points outside the plasma take the profiles and the outboard
        !! geometry just inside the boundary.
        class(axisym_joint_t), intent(inout) :: self
        real(dp), intent(in) :: z(:), x(:)
        type(geqdsk_plasma_t), intent(in) :: eq
        real(dp), intent(out) :: v(:)
        real(dp) :: psin, a, c, s, ds, f(N_PROFILES, 1), df(N_PROFILES, 1), row(size(x)), c0, o(8)
        integer :: i
        self%flow%eq = eq
        do i = 1, size(v)
            o = self%v_obs(i, :)
            call eq%label(o(2), o(3), psin, a, c)
            psin = min(max(psin, 1.0e-6_dp), 1 - 1.0e-6_dp)
            call eq%toroidal_flux(psin, s, ds)
            call self%pp%prof%evaluate(z(:self%pp%n_prof), [s], f, df)
            call self%flow%design_at(o(2), o(3), o(4:6), nint(o(1)), psin, f(P_TI, 1), &
                df(P_TI, 1) * ds, df(P_NE, 1) / f(P_NE, 1) * ds, row, c0)
            v(i) = c0 + dot_product(row, x)
        end do
    end subroutine joint_velocities

    subroutine joint_kinetic_pressure(self, z, eq, s, p)
        !! Toroidal-flux labels s of p_psin in eq and the kinetic pressure there.
        class(axisym_joint_t), intent(in) :: self
        real(dp), intent(in) :: z(:)
        type(geqdsk_plasma_t), intent(in) :: eq
        real(dp), allocatable, intent(out) :: s(:), p(:)
        real(dp) :: ds
        integer :: k
        allocate(s(size(self%p_psin)), p(size(self%p_psin)))
        do k = 1, size(s)
            call eq%toroidal_flux(self%p_psin(k), s(k), ds)
        end do
        call self%pp%prof%pressure(z(:self%pp%n_prof), s, p)
    end subroutine joint_kinetic_pressure

    subroutine joint_residual(self, theta, r, ok)
        class(axisym_joint_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        type(geqdsk_plasma_t) :: eq
        real(dp), allocatable :: sig(:)
        call self%fb%signals(theta(:self%n_fb()), sig, ok, eq)
        if (.not. ok) return
        call self%rows_at(theta, sig, eq, r, ok)
    end subroutine joint_residual

    subroutine joint_rows_at(self, theta, sig, eq, r, ok)
        !! Residual at theta from the signals sig of its solved equilibrium eq,
        !! which becomes the equilibrium of the profile posterior.
        class(axisym_joint_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:), sig(:)
        type(geqdsk_plasma_t), intent(in) :: eq
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: s(:), p(:)
        integer :: nf, nr, np, k
        nf = self%n_fb()
        nr = self%fb%n_residuals()
        np = self%pp%n_residuals()
        call self%fb%rows(theta(:nf), sig, r(:nr))
        self%pp%eq = eq
        call self%pp%residual(theta(nf + 1:nf + self%pp%n), r(nr + 1:nr + np), ok)
        if (.not. ok) return
        call self%kinetic_pressure(theta(nf + 1:), eq, s, p)
        do k = 1, size(p)
            r(nr + np + k) = (eq%pressure(self%p_psin(k)) - p(k)) / self%p_sigma(k)
        end do
        if (self%n_flow() == 0) return
        call flow_rows(self, theta, eq, r(nr + np + size(p) + 1:))
    end subroutine joint_rows_at

    subroutine flow_rows(self, theta, eq, r)
        !! Whitened velocity rows, then the whitened flow prior rows.
        class(axisym_joint_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        type(geqdsk_plasma_t), intent(in) :: eq
        real(dp), intent(out) :: r(:)
        integer :: nv, nl
        nv = size(self%v_obs, 1)
        nl = size(theta) - self%n_flow()
        call self%velocities(theta(self%n_fb() + 1:), self%flow_latents(theta(nl + 1:)), eq, r(:nv))
        r(:nv) = (r(:nv) - self%v_obs(:, 7)) / self%v_obs(:, 8)
        r(nv + 1:) = theta(nl + 1:)
    end subroutine flow_rows

    subroutine joint_jacobian(self, theta, jac)
        class(axisym_joint_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: jac(:, :)
        type(geqdsk_plasma_t) :: eq0
        type(geqdsk_plasma_t), allocatable :: eqs(:)
        real(dp), allocatable :: r0(:), rp(:), rm(:), t(:, :), jpp(:, :), s(:), p(:), z_bar(:), h(:), &
            t1(:), fp(:), fm(:)
        real(dp) :: h1
        logical, allocatable :: ok(:), done(:), pending(:)
        logical :: ok0, okp, okm
        integer :: nf, nr, np, n, k, j, attempt, nv
        if (allocated(self%jac_theta)) then
            if (size(self%jac_theta) == size(theta)) then
                if (all(self%jac_theta == theta) .and. self%jac_step == self%fb%fd_relative &
                    .and. self%jac_tolerance == self%fb%tolerance) then
                    jac = self%jac_saved
                    return
                end if
            end if
        end if
        nf = self%n_fb()
        nr = self%fb%n_residuals()
        np = self%pp%n_residuals()
        n = self%n_residuals()
        allocate(jac(n, size(theta)), r0(n), rp(n), rm(n))
        jac = 0
        call self%residual(theta, r0, ok0)
        if (.not. ok0) error stop 'axisym joint: no equilibrium at the point'
        eq0 = self%pp%eq
        ! Profile columns at the equilibrium of theta.
        call self%pp%jacobian(theta(nf + 1:nf + self%pp%n), jpp)
        jac(nr + 1:nr + np, nf + 1:nf + self%pp%n) = jpp
        call self%kinetic_pressure(theta(nf + 1:), eq0, s, p)
        allocate(z_bar(self%pp%n_prof))
        do k = 1, size(s)
            z_bar = 0
            call self%pp%prof%pressure_vjp(theta(nf + 1:nf + self%pp%n_prof), s(k:k), [1.0_dp], z_bar)
            jac(nr + np + k, nf + 1:nf + self%pp%n_prof) = -z_bar / self%p_sigma(k)
        end do
        ! Velocity rows against profile and flow latents at the fixed equilibrium.
        if (self%n_flow() > 0) then
            nv = n - (nr + np + size(s))
            allocate(fp(nv), fm(nv))
            t1 = theta
            do k = nf + 1, size(theta)
                h1 = 1.0e-5_dp * max(abs(theta(k)), 1.0_dp)
                t1(k) = theta(k) + h1
                call flow_rows(self, t1, eq0, fp)
                t1(k) = theta(k) - h1
                call flow_rows(self, t1, eq0, fm)
                t1(k) = theta(k)
                jac(n - nv + 1:, k) = (fp - fm) / (2 * h1)
            end do
        end if
        ! Free-boundary columns by re-solved central differences, both sides of
        ! every pending column in one batch. Where a side does not converge, the
        ! step shrinks twice by 4, then one side is used.
        h = [(self%fb%fd_relative * max(abs(theta(k)), 1.0_dp), k = 1, nf)]
        allocate(done(nf))
        done = .false.
        do attempt = 1, 3
            pending = .not. done
            t = fd_points(theta(:nf), h, done)
            call self%fb%solve_points(t, ok, eqs, theta(:nf))
            j = 0
            do k = 1, nf
                if (.not. pending(k)) cycle
                j = j + 2
                if (.not. (ok(j - 1) .and. ok(j))) cycle
                call residual_of(j - 1, rp, okp)
                call residual_of(j, rm, okm)
                if (.not. (okp .and. okm)) cycle
                jac(:, k) = (rp - rm) / (2 * h(k))
                done(k) = .true.
            end do
            if (all(done)) exit
            if (attempt < 3) where (.not. done) h = h / 4
        end do
        j = 0
        do k = 1, nf
            if (.not. pending(k)) cycle
            j = j + 2
            if (done(k)) cycle
            okp = ok(j - 1)
            if (okp) call residual_of(j - 1, rp, okp)
            okm = ok(j)
            if (okm) call residual_of(j, rm, okm)
            if (okp) then
                jac(:, k) = (rp - r0) / h(k)
            else if (okm) then
                jac(:, k) = (r0 - rm) / h(k)
            else
                write(error_unit, '(A)') 'axisym joint: no derivative for '//trim(self%fb%names(k))
                error stop 'axisym joint: derivative solve failed'
            end if
        end do
        self%pp%eq = eq0
        self%jac_theta = theta
        self%jac_saved = jac
        self%jac_step = self%fb%fd_relative
        self%jac_tolerance = self%fb%tolerance
    contains
        subroutine residual_of(i, r, okr)
            integer, intent(in) :: i
            real(dp), intent(out) :: r(:)
            logical, intent(out) :: okr
            real(dp), allocatable :: tt(:), current(:), pk(:), fk(:), sig(:)
            real(dp) :: ip, paxis
            tt = theta
            tt(:nf) = t(:, i)
            call self%fb%inputs(t(:, i), current, ip, paxis, pk, fk)
            sig = self%fb%predict(eqs(i), current)
            call self%rows_at(tt, sig, eqs(i), r, okr)
        end subroutine residual_of
    end subroutine joint_jacobian

    real(dp) function joint_log_normalization(self) result(v)
        class(axisym_joint_t), intent(in) :: self
        v = self%fb%log_normalization() + self%pp%log_normalization() &
            - sum(log(sqrt(2 * pi) * self%p_sigma))
        if (self%n_flow() > 0) v = v - sum(log(sqrt(2 * pi) * self%v_obs(:, 8))) &
            - sum(log(sqrt(2 * pi) * self%flow_sd(self%flow_free)))
    end function joint_log_normalization

    logical function joint_proper_prior(self)
        class(axisym_joint_t), intent(in) :: self
        joint_proper_prior = self%fb%proper_prior()
    end function joint_proper_prior

    subroutine joint_draw_prior(self, rng, theta, ok)
        class(axisym_joint_t), intent(in) :: self
        type(rng_t), intent(inout) :: rng
        real(dp), intent(out) :: theta(:)
        logical, intent(out) :: ok
        integer :: nf, k
        nf = self%n_fb()
        call self%fb%draw_prior(rng, theta(:nf), ok)
        if (ok) call self%pp%draw_prior(rng, theta(nf + 1:nf + self%pp%n), ok)
        do k = nf + self%pp%n + 1, size(theta)
            call rng_normal(rng, theta(k))
        end do
    end subroutine joint_draw_prior

end module tiago_axisym_joint
