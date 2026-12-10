module tiago_impurity_flow
    !! Velocity of a trace impurity of charge Z in an axisymmetric G-EQDSK
    !! equilibrium from its radial force balance, with the radial electric field
    !! and the poloidal-flow coefficient as latents (docs/impurity-flow.md).
    !! With E = -dPhi/dpsi_N grad psi_N, p_I = n_I T_I and Delta psi = psi_b - psi_axis,
    !!     v = omega R e_phi + (K/n) B,
    !!     omega = [dPhi/dpsi_N + (dT/dpsi_N + T dln n_I/dpsi_N) / Z] / Delta psi,
    !!     K/n = k_N F (dT/dpsi_N) / (Delta psi B_phi,out^2),
    !! T in eV, F = R B_phi. The latents are E_r = -dPhi/dR and k_N at the
    !! outboard point of each surface on the horizontal line through the axis
    !! (piecewise linear between knots in psi_N, constant beyond), the impurity
    !! peaking a_n with dln n_I/dpsi_N = a_n dln n_e/dpsi_N, and one velocity
    !! offset per group. There k_N is the vertical velocity in units of
    !! (dT/dR) / B_phi. A measurement is v . l + offset with the unit vector l
    !! given in (e_R, e_phi, e_Z), so the model is linear in the latents and the
    !! posterior Gaussian.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use tiago_geqdsk_plasma, only: geqdsk_plasma_t
    implicit none
    private

    type, public :: impurity_flow_t
        type(geqdsk_plasma_t) :: eq
        real(dp) :: charge = 7
        real(dp), allocatable :: knots(:) !! psi_N of the E_r and k_N knots, increasing
        integer :: n_groups = 1
        !> Profile table on increasing psi_N: T [eV], dT/dpsi_N [eV], dln n_e/dpsi_N.
        real(dp), allocatable :: p_psin(:), p_t(:), p_dt(:), p_dlnn(:)
    contains
        procedure :: midplane => flow_midplane
        procedure :: n_latents => flow_n_latents
        procedure :: design => flow_design
        procedure :: design_at => flow_design_at
        procedure :: velocity => flow_velocity
        procedure :: outboard => flow_outboard
    end type impurity_flow_t

    public :: gaussian_posterior

contains

    subroutine flow_midplane(self, psin, r, g, bphi)
        !! Outboard point r [m] of psi_N on the horizontal line through the axis,
        !! dpsi_N/dR [1/m] and B_phi [T] there.
        class(impurity_flow_t), intent(in) :: self
        real(dp), intent(in) :: psin
        real(dp), intent(out) :: r, g, bphi
        real(dp) :: lo, hi, x, c, b(3)
        integer :: it
        lo = self%eq%r_axis
        hi = self%eq%r(self%eq%nw)
        do it = 1, 60
            r = (lo + hi) / 2
            call self%eq%label(r, self%eq%z_axis, x, g, c)
            if (x < psin) then
                lo = r
            else
                hi = r
            end if
        end do
        call self%eq%label(r, self%eq%z_axis, x, g, c)
        call self%eq%field(r, self%eq%z_axis, b)
        bphi = b(2)
    end subroutine flow_midplane

    integer function flow_n_latents(self) result(n)
        class(impurity_flow_t), intent(in) :: self
        n = 2 * size(self%knots) + 1 + self%n_groups
    end function flow_n_latents

    subroutine flow_design(self, r, z, l, group, row, c0)
        !! v . l + offset = c0 + row . theta at the point (r, z) [m] for the
        !! latents theta = (E_r knots [V/m], k_N knots, a_n, offsets [m/s]).
        class(impurity_flow_t), intent(in) :: self
        real(dp), intent(in) :: r, z, l(3)
        integer, intent(in) :: group
        real(dp), intent(out) :: row(:), c0
        real(dp) :: psin, a, c
        call self%eq%label(r, z, psin, a, c)
        if (psin <= 0 .or. psin >= 1) error stop 'impurity_flow: point outside the plasma'
        call self%design_at(r, z, l, group, psin, interp(self%p_psin, self%p_t, psin), &
            interp(self%p_psin, self%p_dt, psin), interp(self%p_psin, self%p_dlnn, psin), row, c0)
    end subroutine flow_design

    subroutine flow_design_at(self, r, z, l, group, psin, t, dt, dlnn, row, c0)
        !! flow_design with the label psin of the point and T [eV],
        !! dT/dpsi_N [eV] and dln n_e/dpsi_N there given by the caller.
        class(impurity_flow_t), intent(in) :: self
        real(dp), intent(in) :: r, z, l(3), psin, t, dt, dlnn
        integer, intent(in) :: group
        real(dp), intent(out) :: row(:), c0
        real(dp) :: b(3), h(size(self%knots)), dpsi, g, bphi, rot, par, rout
        integer :: nk
        nk = size(self%knots)
        call self%eq%field(r, z, b)
        dpsi = self%eq%psi_b - self%eq%psi_axis
        call self%midplane(psin, rout, g, bphi)
        h = hats(self%knots, psin)
        rot = r * l(2) / dpsi
        par = dot_product(b, l) * r * b(2) * dt / (dpsi * bphi**2)
        row = 0
        row(1:nk) = -rot * h / g
        row(nk + 1:2 * nk) = par * h
        row(2 * nk + 1) = rot * t * dlnn / self%charge
        row(2 * nk + 1 + group) = 1
        c0 = rot * dt / self%charge
    end subroutine flow_design_at

    function flow_velocity(self, r, z, theta) result(v)
        !! Velocity (v_R, v_phi, v_Z) [m/s] at (r, z) for the latents theta.
        class(impurity_flow_t), intent(in) :: self
        real(dp), intent(in) :: r, z, theta(:)
        real(dp) :: v(3), row(size(theta)), c0, e(3, 3)
        integer :: i
        e = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]) * 1.0_dp
        do i = 1, 3
            call self%design(r, z, e(:, i), 1, row, c0)
            row(2 * size(self%knots) + 2:) = 0
            v(i) = c0 + dot_product(row, theta)
        end do
    end function flow_velocity

    subroutine flow_outboard(self, psin, theta, cov, r, er, er_sd, kn, kn_sd)
        !! R_out [m], E_r [V/m] and k_N with their standard deviations at psi_N.
        class(impurity_flow_t), intent(in) :: self
        real(dp), intent(in) :: psin, theta(:), cov(:, :)
        real(dp), intent(out) :: r, er, er_sd, kn, kn_sd
        real(dp) :: w(size(theta)), g, bphi
        integer :: nk
        nk = size(self%knots)
        call self%midplane(psin, r, g, bphi)
        w = 0
        w(1:nk) = hats(self%knots, psin)
        er = dot_product(w, theta)
        er_sd = sqrt(max(dot_product(w, matmul(cov, w)), 0.0_dp))
        w = 0
        w(nk + 1:2 * nk) = hats(self%knots, psin)
        kn = dot_product(w, theta)
        kn_sd = sqrt(max(dot_product(w, matmul(cov, w)), 0.0_dp))
    end subroutine flow_outboard

    subroutine gaussian_posterior(a, y, sigma, mu0, sd0, mean, cov, info)
        !! Posterior of theta ~ N(mu0, diag(sd0^2)) given y ~ N(a theta, diag(sigma^2)).
        real(dp), intent(in) :: a(:, :), y(:), sigma(:), mu0(:), sd0(:)
        real(dp), intent(out) :: mean(:), cov(:, :)
        integer, intent(out) :: info
        real(dp), allocatable :: aw(:, :)
        integer :: n, i
        external :: dposv
        n = size(a, 2)
        aw = a
        do i = 1, size(y)
            aw(i, :) = a(i, :) / sigma(i)**2
        end do
        cov = matmul(transpose(aw), a)
        mean = matmul(transpose(aw), y) + mu0 / sd0**2
        do i = 1, n
            cov(i, i) = cov(i, i) + 1 / sd0(i)**2
        end do
        ! solve for the mean and the covariance with one factorization
        block
            real(dp) :: rhs(n, n + 1)
            rhs = 0
            rhs(:, 1) = mean
            do i = 1, n
                rhs(i, i + 1) = 1
            end do
            call dposv('L', n, n + 1, cov, n, rhs, n, info)
            if (info /= 0) return
            mean = rhs(:, 1)
            cov = rhs(:, 2:)
        end block
    end subroutine gaussian_posterior

    pure function hats(knots, x) result(h)
        !! Piecewise linear basis on knots, constant beyond the end knots.
        real(dp), intent(in) :: knots(:), x
        real(dp) :: h(size(knots)), t
        integer :: i, n
        n = size(knots)
        h = 0
        if (n == 1 .or. x <= knots(1)) then
            h(1) = 1
        else if (x >= knots(n)) then
            h(n) = 1
        else
            do i = 1, n - 1
                if (x <= knots(i + 1)) exit
            end do
            t = (x - knots(i)) / (knots(i + 1) - knots(i))
            h(i) = 1 - t
            h(i + 1) = t
        end if
    end function hats

    pure real(dp) function interp(xs, ys, x) result(y)
        real(dp), intent(in) :: xs(:), ys(:), x
        y = dot_product(hats(xs, x), ys)
    end function interp

end module tiago_impurity_flow
