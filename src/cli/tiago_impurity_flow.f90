program tiago_impurity_flow_cli
    !! Radial electric field and poloidal-flow coefficient of a trace impurity
    !! fitted to measured velocities in a G-EQDSK equilibrium
    !! (docs/impurity-flow.md).
    !! Usage: tiago_impurity_flow input.nml
    !!
    !! &impurity_flow
    !!   geqdsk = 'eq.geqdsk'
    !!   profiles = 'profiles.csv'     ! psin,ti,dti_dpsin,dlnne_dpsin [eV, eV, 1]
    !!   velocities = 'v.csv'          ! group,R,Z,l_R,l_phi,l_Z,value,sigma [m, m/s]
    !!   output = 'flow'
    !!   charge = 7
    !!   knots = 0.1, 0.4, 0.7, 0.9, 0.98
    !!   er_mean = 0, er_sd = 5e4      ! per knot [V/m]; one value applies to all
    !!   kn_mean = 0, kn_sd = 3        ! per knot
    !!   an_mean = 1, an_sd = 1        ! impurity peaking dln n_I = a_n dln n_e
    !!   offset_sd = 5e3, 0            ! per group [m/s], 0 = no offset
    !!   grid = 101                    ! psi_N points of the profile output
    !! /
    !!
    !! Writes <output>_latents.csv, <output>_covariance.csv,
    !! <output>_profiles.csv (psin,R,er,er_sd,kn,kn_sd at the outboard midplane)
    !! and <output>_predictions.csv.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use tiago_geqdsk_plasma, only: read_geqdsk_plasma
    use tiago_impurity_flow, only: impurity_flow_t, gaussian_posterior
    implicit none
    integer, parameter :: maxk = 64, maxg = 16
    character(len=1024) :: nml, geqdsk, profiles, velocities, output
    real(dp) :: charge, knots(maxk), er_mean(maxk), er_sd(maxk), kn_mean(maxk), kn_sd(maxk), &
        an_mean, an_sd, offset_sd(maxg)
    integer :: grid
    namelist /impurity_flow/ geqdsk, profiles, velocities, output, charge, knots, er_mean, er_sd, &
        kn_mean, kn_sd, an_mean, an_sd, offset_sd, grid

    type(impurity_flow_t) :: m
    character(len=:), allocatable :: message
    real(dp), allocatable :: tab(:, :), obs(:, :), a(:, :), y(:), c0(:), mu0(:), sd0(:), mean(:), cov(:, :)
    real(dp) :: r, er, esd, kn, ksd, x
    integer :: unit, ierr, nk, n, i, j, ng
    logical, allocatable :: keep(:)

    geqdsk = ''
    profiles = ''
    velocities = ''
    output = 'flow'
    charge = 7
    knots = -1
    er_mean = huge(1.0_dp)
    er_sd = huge(1.0_dp)
    kn_mean = huge(1.0_dp)
    kn_sd = huge(1.0_dp)
    an_mean = 1
    an_sd = 1
    offset_sd = -1
    grid = 101
    call get_command_argument(1, nml)
    open(newunit=unit, file=trim(nml), status='old', action='read')
    read(unit, nml=impurity_flow)
    close(unit)

    call read_geqdsk_plasma(trim(geqdsk), m%eq, ierr, message)
    if (ierr /= 0) error stop message
    nk = count(knots >= 0)
    if (nk < 1) error stop 'impurity_flow: knots missing'
    m%knots = knots(:nk)
    m%charge = charge
    tab = read_table(trim(profiles), 4)
    m%p_psin = tab(:, 1)
    m%p_t = tab(:, 2)
    m%p_dt = tab(:, 3)
    m%p_dlnn = tab(:, 4)
    obs = read_table(trim(velocities), 8)
    n = size(obs, 1)
    ng = nint(maxval(obs(:, 1)))
    if (ng > maxg .or. minval(obs(:, 1)) < 1) error stop 'impurity_flow: groups 1..16'
    m%n_groups = ng

    allocate(a(n, m%n_latents()), y(n), c0(n))
    do i = 1, n
        call m%design(obs(i, 2), obs(i, 3), obs(i, 4:6), nint(obs(i, 1)), a(i, :), c0(i))
        y(i) = obs(i, 7) - c0(i)
    end do
    mu0 = [fill(er_mean, nk, 0.0_dp), fill(kn_mean, nk, 0.0_dp), an_mean, (0.0_dp, j = 1, ng)]
    sd0 = [fill(er_sd, nk, 5.0e4_dp), fill(kn_sd, nk, 3.0_dp), an_sd, (max(offset_sd(j), 0.0_dp), j = 1, ng)]
    ! latents with zero prior sd (groups without an offset, a fixed a_n) stay at their mean
    keep = sd0 > 0
    y = y - matmul(a(:, pack([(j, j = 1, size(keep))], .not. keep)), pack(mu0, .not. keep))
    allocate(mean(count(keep)), cov(count(keep), count(keep)))
    call gaussian_posterior(a(:, pack([(j, j = 1, size(keep))], keep)), y, obs(:, 8), &
        pack(mu0, keep), pack(sd0, keep), mean, cov, ierr)
    if (ierr /= 0) error stop 'impurity_flow: posterior precision not positive definite'
    mean = unpack(mean, keep, mu0)
    cov = expand(cov, keep)

    open(newunit=unit, file=trim(output)//'_latents.csv', status='replace')
    write(unit, '(A)') 'name,prior_mean,prior_sd,mean,sd'
    do j = 1, size(mean)
        write(unit, '(A,4(",",ES24.16))') trim(latent_name(j)), mu0(j), sd0(j), mean(j), sqrt(cov(j, j))
    end do
    close(unit)
    open(newunit=unit, file=trim(output)//'_covariance.csv', status='replace')
    do j = 1, size(mean)
        write(unit, '(*(ES24.16,:,","))') cov(j, :)
    end do
    close(unit)
    open(newunit=unit, file=trim(output)//'_profiles.csv', status='replace')
    write(unit, '(A)') 'psin,R,er,er_sd,kn,kn_sd'
    do i = 1, grid
        x = 0.01_dp + 0.98_dp * (i - 1) / max(grid - 1, 1)
        call m%outboard(x, mean, cov, r, er, esd, kn, ksd)
        write(unit, '(6(ES24.16,:,","))') x, r, er, esd, kn, ksd
    end do
    close(unit)
    open(newunit=unit, file=trim(output)//'_predictions.csv', status='replace')
    write(unit, '(A)') 'group,measured,predicted,sigma'
    do i = 1, n
        write(unit, '(I0,3(",",ES24.16))') nint(obs(i, 1)), obs(i, 7), c0(i) + dot_product(a(i, :), mean), obs(i, 8)
    end do
    close(unit)

contains

    function fill(v, k, default) result(out)
        !! The first k entries of v, one given value repeated, or the default.
        real(dp), intent(in) :: v(:), default
        integer, intent(in) :: k
        real(dp) :: out(k)
        integer :: given
        given = count(v /= huge(1.0_dp))
        if (given == 0) then
            out = default
        else if (given == 1) then
            out = v(1)
        else if (given >= k) then
            out = v(:k)
        else
            error stop 'impurity_flow: give one prior value or one per knot'
        end if
    end function fill

    function expand(c, mask) result(out)
        real(dp), intent(in) :: c(:, :)
        logical, intent(in) :: mask(:)
        real(dp) :: out(size(mask), size(mask))
        integer, allocatable :: idx(:)
        integer :: k
        idx = pack([(k, k = 1, size(mask))], mask)
        out = 0
        out(idx, idx) = c
    end function expand

    function latent_name(j) result(name)
        integer, intent(in) :: j
        character(len=32) :: name
        if (j <= nk) then
            write(name, '(A,I0,A)') 'ER(', j, ')'
        else if (j <= 2 * nk) then
            write(name, '(A,I0,A)') 'KN(', j - nk, ')'
        else if (j == 2 * nk + 1) then
            name = 'AN'
        else
            write(name, '(A,I0,A)') 'OFFSET(', j - 2 * nk - 1, ')'
        end if
    end function latent_name

    function read_table(path, ncol) result(t)
        !! CSV with one header line and ncol numeric columns.
        character(*), intent(in) :: path
        integer, intent(in) :: ncol
        real(dp), allocatable :: t(:, :)
        real(dp) :: row(ncol)
        integer :: u, ios, k
        open(newunit=u, file=path, status='old', action='read')
        read(u, *)
        k = 0
        do
            read(u, *, iostat=ios) row
            if (ios /= 0) exit
            k = k + 1
        end do
        allocate(t(k, ncol))
        rewind(u)
        read(u, *)
        do k = 1, size(t, 1)
            read(u, *) t(k, :)
        end do
        close(u)
    end function read_table

end program tiago_impurity_flow_cli
