program test_impurity_flow
    !! Impurity flow from radial force balance on the analytic limited
    !! Cerfon-Freidberg equilibrium (tests/analytic):
    !! 1. at points on and off the midplane, E + v x B equals grad p_I / (Z e n_I)
    !!    as vectors, with E = -dPhi/dpsi_N grad psi_N built from the E_r latent;
    !! 2. at the outboard midplane, E_R = -dPhi/dR is the E_r latent and the
    !!    vertical velocity is k_N (dT/dR) / B_phi;
    !! 3. planted E_r, k_N and a toroidal-view offset are recovered from noisy
    !!    toroidal and vertical views within four posterior standard deviations.
    !! Usage: test_impurity_flow <geqdsk>
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortnum_status, only: fortnum_status_t
    use tiago_geqdsk_plasma, only: read_geqdsk_plasma
    use tiago_impurity_flow, only: impurity_flow_t, gaussian_posterior
    implicit none
    type(impurity_flow_t) :: m
    type(rng_t) :: rng
    type(fortnum_status_t) :: status
    character(len=1024) :: path
    character(len=:), allocatable :: message
    real(dp), allocatable :: truth(:), a(:, :), y(:), sig(:), mu0(:), sd0(:), mean(:), cov(:, :), row(:)
    real(dp) :: v(3), b(3), e(3), f(3), lhs(3), psin, gr, gz, dpsi, phip, r, z, c0, err, &
        rout, er, er_sd, kn, kn_sd, ti, dti, dlnn, gr_out, noise
    real(dp), parameter :: pts(2, 4) = reshape([1.85_dp, 0.0_dp, 1.75_dp, 0.25_dp, &
        1.40_dp, -0.20_dp, 2.05_dp, 0.10_dp], [2, 4])
    integer :: ierr, i, k, nk, n, info
    logical :: fail

    call get_command_argument(1, path)
    call read_geqdsk_plasma(trim(path), m%eq, ierr, message)
    if (ierr /= 0) error stop message
    m%charge = 7
    m%knots = [0.1_dp, 0.4_dp, 0.7_dp, 0.9_dp, 0.98_dp]
    m%n_groups = 2
    m%p_psin = [(0.01_dp * i, i = 0, 100)]
    m%p_t = 2.0e3_dp * (1 - 0.9_dp * m%p_psin)
    m%p_dt = [(-1.8e3_dp, i = 0, 100)]
    m%p_dlnn = -0.4_dp / (1 - 0.5_dp * m%p_psin) * 0.5_dp
    nk = size(m%knots)
    truth = [1.5e4_dp, 2.0e4_dp, 1.8e4_dp, 1.0e4_dp, -5.0e3_dp, &
        0.3_dp, 0.5_dp, 0.2_dp, 1.2_dp, 0.8_dp, 1.0_dp, 3.0e3_dp, 0.0_dp]
    fail = .false.
    dpsi = m%eq%psi_b - m%eq%psi_axis

    ! 1. Vector force balance.
    do k = 1, size(pts, 2)
        r = pts(1, k)
        z = pts(2, k) + m%eq%z_axis
        call m%eq%label(r, z, psin, gr, gz)
        call m%eq%field(r, z, b)
        v = m%velocity(r, z, truth)
        call m%outboard(psin, truth, 0 * spread(truth, 1, size(truth)), rout, er, er_sd, kn, kn_sd)
        call m%midplane(psin, rout, gr_out, c0)
        phip = -er / gr_out
        e = -phip * [gr, 0.0_dp, gz]
        ti = lin(m%p_psin, m%p_t, psin)
        dti = lin(m%p_psin, m%p_dt, psin)
        dlnn = lin(m%p_psin, m%p_dlnn, psin)
        f = (dti + truth(2 * nk + 1) * ti * dlnn) / m%charge * [gr, 0.0_dp, gz]
        lhs = e + [v(2) * b(3) - v(3) * b(2), v(3) * b(1) - v(1) * b(3), v(1) * b(2) - v(2) * b(1)]
        err = maxval(abs(lhs - f)) / maxval(abs(f))
        write(*, '(A,2F7.3,A,ES10.2)') 'force balance at', r, z, ': relative error', err
        if (err > 1e-10_dp) fail = .true.
    end do

    ! 2. Outboard midplane conventions.
    psin = 0.7_dp
    call m%outboard(psin, truth, 0 * spread(truth, 1, size(truth)), rout, er, er_sd, kn, kn_sd)
    call m%eq%label(rout, m%eq%z_axis, c0, gr, gz)
    call m%eq%field(rout, m%eq%z_axis, b)
    v = m%velocity(rout, m%eq%z_axis, truth)
    err = abs(v(3) - kn * lin(m%p_psin, m%p_dt, psin) * gr / b(2)) / abs(v(3))
    write(*, '(A,ES10.2)') 'outboard v_Z against k_N dT/dR / B_phi: relative error', err
    if (err > 1e-10_dp) fail = .true.
    if (abs(c0 - psin) > 1e-8_dp .or. abs(er - truth(3)) > 1e-8_dp) fail = .true.

    ! 3. Recovery from 20 toroidal and 20 vertical views, 1 km/s noise.
    n = 40
    allocate(a(n, size(truth)), y(n), sig(n), row(size(truth)))
    call rng_seed(rng, 37_8, status)
    do i = 1, n
        psin = 0.08_dp + 0.9_dp * mod(i - 1, 20) / 19
        call m%outboard(psin, truth, 0 * spread(truth, 1, size(truth)), rout, er, er_sd, kn, kn_sd)
        if (i <= 20) then
            call m%design(rout, m%eq%z_axis + 0.02_dp, unit([0.2_dp, -0.98_dp, 0.05_dp]), 1, row, c0)
        else
            call m%design(rout, m%eq%z_axis + 0.02_dp, unit([0.03_dp, 0.05_dp, 1.0_dp]), 2, row, c0)
        end if
        sig(i) = 1.0e3_dp
        call rng_normal(rng, noise)
        y(i) = dot_product(row, truth) + sig(i) * noise
        a(i, :) = row
    end do
    mu0 = [(0.0_dp, i = 1, nk), (0.5_dp, i = 1, nk), truth(2 * nk + 1), 0.0_dp, 0.0_dp]
    sd0 = [(5.0e4_dp, i = 1, nk), (3.0_dp, i = 1, nk), 0.05_dp, 5.0e3_dp, 1.0e-3_dp]
    allocate(mean(size(truth)), cov(size(truth), size(truth)))
    call gaussian_posterior(a, y, sig, mu0, sd0, mean, cov, info)
    if (info /= 0) error stop 'posterior not positive definite'
    do i = 1, 2 * nk + 2
        err = abs(mean(i) - truth(i)) / sqrt(cov(i, i))
        write(*, '(A,I3,3ES12.4,F7.2)') 'latent', i, truth(i), mean(i), sqrt(cov(i, i)), err
        if (err > 4) fail = .true.
    end do
    if (sqrt(cov(nk + 3, nk + 3)) > 0.3_dp) fail = .true.
    if (fail) error stop 'impurity flow test failed'

contains

    function unit(x) result(u)
        real(dp), intent(in) :: x(3)
        real(dp) :: u(3)
        u = x / norm2(x)
    end function unit

    real(dp) function lin(xs, ys, x)
        real(dp), intent(in) :: xs(:), ys(:), x
        integer :: j
        j = min(max(int((x - xs(1)) / (xs(2) - xs(1))) + 1, 1), size(xs) - 1)
        lin = ys(j) + (ys(j + 1) - ys(j)) * (x - xs(j)) / (xs(j + 1) - xs(j))
    end function lin

end program test_impurity_flow
