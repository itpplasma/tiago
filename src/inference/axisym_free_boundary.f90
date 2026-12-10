module tiago_axisym_free_boundary
    !! Magnetic reconstruction on an axisymmetric free-boundary equilibrium from
    !! an external provider process (docs/axisymmetric-free-boundary.md).
    !! Each evaluation writes a request file, runs
    !!     <command> request.txt equilibrium.geqdsk
    !! in the work directory, reads the G-EQDSK and predicts the sensors of the
    !! machine from the coil currents and the plasma current. Parameters are
    !! CURRENT(g) [A], PLASMA_CURRENT [A], PRESSURE_AXIS [Pa] for the
    !! ConstrainPaxisIp profiles, or PPRIME(k) and FFPRIME(k), the values at knot
    !! k of p' and F F' in psi_N, which the provider scales together to the
    !! plasma current. They are fitted as value / scale. Besides the sensors,
    !! data rows may hold the pressure [Pa] or the outboard-midplane j_phi
    !! [A/m^2] or <j.B> [A T/m^2] at given psi_N, followed by MSE pi-polarization angles [rad]
    !! (docs/mse.md) from the G-EQDSK field. Derivatives are central differences with a cold provider
    !! solve per side, one-sided where one side does not converge. The solves of
    !! one Jacobian run as `jobs` provider processes at a time, each in its own
    !! directory, and the last Jacobian is reused at the same point.
    use, intrinsic :: iso_fortran_env, only: dp => real64, i32 => int32, error_unit
    use fortnum_rng, only: rng_t, rng_normal
    use tiago_local_posterior, only: local_posterior_t
    use tiago_axisym_machine, only: axisym_machine_t
    use tiago_geqdsk_plasma, only: geqdsk_plasma_t, read_geqdsk_plasma
    use tiago_geqdsk_surfaces, only: flux_surface_t, flux_surface, surface_jdotb
    use tiago_diagnostic_types, only: mse_channel_t
    use tiago_mse, only: mse_geometry, mse_angles
    implicit none
    private

    public :: fd_points

    real(dp), parameter :: pi = acos(-1.0_dp)

    type, public, extends(local_posterior_t) :: axisym_free_boundary_t
        type(axisym_machine_t) :: machine
        character(len=:), allocatable :: machine_path, command, workdir
        !> Request values: grid nx, ny, rmin, rmax, zmin, zmax and the solver
        !> tolerance, then the physics fvac [T m], alpha_m, alpha_n.
        integer :: nx = 33, ny = 33
        real(dp) :: rmin = 0.1_dp, rmax = 2.0_dp, zmin = -1.0_dp, zmax = 1.0_dp
        real(dp) :: tolerance = 1.0e-6_dp, fvac = 1.0_dp, alpha_m = 1.0_dp, alpha_n = 2.0_dp
        !> Values of the parameters that are not fitted.
        real(dp), allocatable :: coil_current(:)
        real(dp) :: plasma_current = 0, pressure_axis = 0
        !> 'paxis' or 'knots', with the knots in psi_N and the shape values of
        !> p' and F F' there.
        character(len=:), allocatable :: profile
        real(dp), allocatable :: knot_psin(:), pprime_knot(:), ffprime_knot(:)
        !> Profile data rows after the sensors: row_kind 1 pressure, 2 j_phi
        !> at the outboard midplane, 3 <j.B> (docs/bootstrap.md), at the
        !> labels row_psin.
        integer, allocatable :: row_kind(:)
        real(dp), allocatable :: row_psin(:)
        !> MSE channels, data rows after the profile rows.
        type(mse_channel_t), allocatable :: mse(:)
        !> Plasma flux the provider starts from (.npy). Without one, the first
        !> converged solve provides it, so that every later solve starts from
        !> the same state.
        character(len=:), allocatable :: initial
        character(len=32), allocatable :: names(:)
        real(dp), allocatable :: scale(:), prior_mean(:), prior_sigma(:)
        real(dp), allocatable :: data(:), sigma(:)
        real(dp) :: fd_relative = 1.0e-3_dp
        integer :: solves = 0
        !> Provider processes running at the same time for independent solves.
        integer :: jobs = 1
        !> Last Jacobian with the point, step and tolerance it was taken at.
        real(dp), allocatable :: jac_theta(:), jac_saved(:, :)
        real(dp) :: jac_step = 0, jac_tolerance = 0
        !> Point of the last converged solve of fb_signals, whose plasma flux
        !> is <workdir>/near.psi.npy.
        real(dp), allocatable :: near_theta(:)
    contains
        procedure :: residual => fb_residual
        procedure :: jacobian => fb_jacobian
        procedure :: n_residuals => fb_n_residuals
        procedure :: log_normalization => fb_log_normalization
        procedure :: proper_prior => fb_proper_prior
        procedure :: draw_prior => fb_draw_prior
        procedure :: signals => fb_signals
        procedure :: predict => fb_predict
        procedure :: rows => fb_rows
        procedure :: inputs => fb_inputs
        procedure :: solve_points => fb_solve_points
        procedure :: cached_jacobian => fb_cached_jacobian
        procedure :: save_jacobian => fb_save_jacobian
    end type axisym_free_boundary_t

contains

    subroutine fb_inputs(self, theta, current, ip, paxis, pk, fk)
        !! Provider inputs at theta: coil currents, plasma current, axis
        !! pressure and the knot values of p' and F F'.
        class(axisym_free_boundary_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: current(:), pk(:), fk(:)
        real(dp), intent(out) :: ip, paxis
        integer :: k, g
        current = self%coil_current
        ip = self%plasma_current
        paxis = self%pressure_axis
        if (allocated(self%pprime_knot)) then
            pk = self%pprime_knot
            fk = self%ffprime_knot
        else
            allocate(pk(0), fk(0))
        end if
        do k = 1, size(self%names)
            associate (name => self%names(k))
                if (name == 'PLASMA_CURRENT') then
                    ip = theta(k) * self%scale(k)
                else if (name == 'PRESSURE_AXIS') then
                    paxis = theta(k) * self%scale(k)
                else if (index(name, 'CURRENT(') == 1) then
                    read(name(9:index(name, ')') - 1), *) g
                    current(g) = theta(k) * self%scale(k)
                else if (index(name, 'PPRIME(') == 1) then
                    read(name(8:index(name, ')') - 1), *) g
                    pk(g) = theta(k) * self%scale(k)
                else if (index(name, 'FFPRIME(') == 1) then
                    read(name(9:index(name, ')') - 1), *) g
                    fk(g) = theta(k) * self%scale(k)
                else
                    error stop 'axisym free boundary: unknown parameter '//trim(name)
                end if
            end associate
        end do
    end subroutine fb_inputs

    subroutine fb_signals(self, theta, s, ok, eq)
        !! Sensor signals of the equilibrium at theta, solved in the work
        !! directory itself (equilibrium.geqdsk).
        class(axisym_free_boundary_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: s(:)
        logical, intent(out) :: ok
        type(geqdsk_plasma_t), intent(out), optional :: eq
        type(geqdsk_plasma_t) :: solved
        real(dp), allocatable :: current(:), pk(:), fk(:)
        real(dp) :: ip, paxis
        character(len=:), allocatable :: message, request, output
        integer :: status, ierr, attempt
        call self%inputs(theta, current, ip, paxis, pk, fk)
        request = self%workdir//'/request.txt'
        output = self%workdir//'/equilibrium.geqdsk'
        call write_request(self, request, .true., theta)
        ! FreeGSNKE's Newton-Krylov directions are random, so a failed solve
        ! is repeated once, and then once more from the provider's own initial
        ! flux, before the point counts as failed.
        do attempt = 1, 3
            if (attempt == 3) call write_request(self, request, .false., theta)
            call execute_command_line(self%command//' '//request//' '//output, exitstat=status)
            self%solves = self%solves + 1
            ok = status == 0
            if (ok) ok = converged(output//'.status')
            if (ok) then
                call read_geqdsk_plasma(output, solved, ierr, message)
                ok = ierr == 0
                if (.not. ok) then
                    write(error_unit, '(A)') 'axisym free boundary: '//message
                    call execute_command_line('cp '//output//' '//output//'.failed')
                end if
            end if
            if (ok) exit
        end do
        if (.not. ok) return
        call keep_initial(self, output)
        call execute_command_line('cp '//output//'.psi.npy '//self%workdir//'/near.psi.npy')
        self%near_theta = theta
        s = self%predict(solved, current)
        if (present(eq)) eq = solved
    end subroutine fb_signals

    subroutine fb_solve_points(self, thetas, ok, eqs, center)
        !! Equilibria of the columns of thetas, solved in the directories
        !! <workdir>/p<j> by up to `jobs` provider processes at a time, with
        !! the retries of fb_signals: once more, then from the provider's own
        !! initial flux. When the points are steps around center and
        !! fb_signals last solved center, a continuation from the flux of
        !! center comes before the provider's own initial flux.
        !! <workdir>/p<j>/equilibrium.geqdsk holds solution j.
        class(axisym_free_boundary_t), intent(inout) :: self
        real(dp), intent(in) :: thetas(:, :)
        logical, allocatable, intent(out) :: ok(:)
        type(geqdsk_plasma_t), allocatable, intent(out) :: eqs(:)
        real(dp), intent(in), optional :: center(:)
        character(len=:), allocatable :: message, list, runner, output
        character(len=32) :: jtext
        integer :: m, j, unit, attempt, ierr, attempts
        logical :: near
        m = size(thetas, 2)
        allocate(ok(m), eqs(m))
        ok = .false.
        if (m == 0) return
        list = self%workdir//'/points.txt'
        runner = self%workdir//'/solve_point.sh'
        open(newunit=unit, file=runner, status='replace', action='write')
        write(unit, '(A)') 'rm -f "$1"/equilibrium.geqdsk "$1"/equilibrium.geqdsk.*'
        write(unit, '(A)') self%command//' "$1/request.txt" "$1/equilibrium.geqdsk" ' &
            //'> "$1/provider.log" 2>&1'
        close(unit)
        near = .false.
        if (present(center) .and. allocated(self%near_theta)) then
            if (size(center) == size(self%near_theta)) near = all(center == self%near_theta)
        end if
        attempts = merge(4, 3, near)
        do j = 1, m
            call execute_command_line('mkdir -p '//point_dir(j))
            call write_request(self, point_dir(j)//'/request.txt', .true., thetas(:, j))
        end do
        do attempt = 1, attempts
            open(newunit=unit, file=list, status='replace', action='write')
            do j = 1, m
                if (ok(j)) cycle
                if (near .and. attempt == 3) call write_request(self, point_dir(j)//'/request.txt', &
                    .true., thetas(:, j), self%workdir//'/near.psi.npy')
                if (attempt == attempts) call write_request(self, point_dir(j)//'/request.txt', &
                    .false., thetas(:, j))
                write(unit, '(A)') point_dir(j)
                self%solves = self%solves + 1
            end do
            close(unit)
            write(jtext, '(I0)') max(self%jobs, 1)
            ! The status files decide, so the exit status of xargs is not used.
            call execute_command_line('xargs -P '//trim(jtext)//' -n 1 sh '//runner//' < '//list)
            do j = 1, m
                if (ok(j)) cycle
                output = point_dir(j)//'/equilibrium.geqdsk'
                if (.not. converged(output//'.status')) cycle
                call read_geqdsk_plasma(output, eqs(j), ierr, message)
                ok(j) = ierr == 0
                if (.not. ok(j)) write(error_unit, '(A)') 'axisym free boundary: '//message
            end do
            if (all(ok)) exit
        end do
        do j = 1, m
            if (ok(j)) then
                call keep_initial(self, point_dir(j)//'/equilibrium.geqdsk')
                exit
            end if
        end do
    contains
        function point_dir(j) result(d)
            integer, intent(in) :: j
            character(len=:), allocatable :: d
            write(jtext, '(I0)') j
            d = self%workdir//'/p'//trim(jtext)
        end function point_dir
    end subroutine fb_solve_points

    subroutine keep_initial(self, output)
        !! Without a given initial flux, the first converged solve provides it.
        type(axisym_free_boundary_t), intent(inout) :: self
        character(*), intent(in) :: output
        if (.not. allocated(self%initial)) self%initial = ''
        if (len(self%initial) > 0) return
        self%initial = self%workdir//'/initial.psi.npy'
        call execute_command_line('cp '//output//'.psi.npy '//self%initial)
    end subroutine keep_initial

    subroutine write_request(self, path, use_initial, theta, start)
        !! Request at theta, starting from the flux start, else from the fit's
        !! initial flux with use_initial, else from the provider's own.
        type(axisym_free_boundary_t), intent(in) :: self
        character(*), intent(in) :: path
        logical, intent(in) :: use_initial
        real(dp), intent(in) :: theta(:)
        character(*), intent(in), optional :: start
        real(dp), allocatable :: current(:), pk(:), fk(:)
        real(dp) :: ip, paxis
        integer :: unit, i
        call self%inputs(theta, current, ip, paxis, pk, fk)
        open(newunit=unit, file=path, status='replace', action='write')
        write(unit, '(A)') 'machine = '//self%machine_path
        write(unit, '(A,I0)') 'nx = ', self%nx
        write(unit, '(A,I0)') 'ny = ', self%ny
        write(unit, '(A,ES24.16)') 'rmin = ', self%rmin
        write(unit, '(A,ES24.16)') 'rmax = ', self%rmax
        write(unit, '(A,ES24.16)') 'zmin = ', self%zmin
        write(unit, '(A,ES24.16)') 'zmax = ', self%zmax
        write(unit, '(A,ES24.16)') 'tolerance = ', self%tolerance
        write(unit, '(A,ES24.16)') 'fvac = ', self%fvac
        write(unit, '(A,ES24.16)') 'alpha_m = ', self%alpha_m
        write(unit, '(A,ES24.16)') 'alpha_n = ', self%alpha_n
        write(unit, '(A,ES24.16)') 'plasma_current = ', ip
        write(unit, '(A,ES24.16)') 'pressure_axis = ', paxis
        if (present(start)) then
            write(unit, '(A)') 'initial = '//start
        else if (allocated(self%initial) .and. use_initial) then
            if (len(self%initial) > 0) write(unit, '(A)') 'initial = '//self%initial
        end if
        if (allocated(self%profile)) then
            if (self%profile == 'knots') then
                write(unit, '(A)') 'profile = knots'
                write(unit, '(A,*(ES24.16,:,","))') 'psin_knots = ', self%knot_psin
                write(unit, '(A,*(ES24.16,:,","))') 'pprime_knots = ', pk
                write(unit, '(A,*(ES24.16,:,","))') 'ffprime_knots = ', fk
            end if
        end if
        do i = 1, size(current)
            write(unit, '(A,I0,A,ES24.16)') 'current(', i, ') = ', current(i)
        end do
        close(unit)
    end subroutine write_request

    function fb_predict(self, eq, current) result(s)
        !! Sensors at the coil currents, profile rows and MSE angles of eq.
        class(axisym_free_boundary_t), intent(in) :: self
        type(geqdsk_plasma_t), intent(in) :: eq
        real(dp), intent(in) :: current(:)
        real(dp), allocatable :: s(:)
        real(dp), allocatable :: rp(:), zp(:), wp(:), rows(:), b(:, :), angles(:)
        real(dp) :: rmid, point(3), coefficients(6), bc(3), phi
        type(flux_surface_t) :: surf
        integer(i32) :: ierr
        character(len=:), allocatable :: message
        integer :: k
        call eq%filaments(rp, zp, wp)
        s = self%machine%sensors%signals([self%machine%r, rp], [self%machine%z, zp], &
            [self%machine%turns * current(self%machine%group), wp])
        if (allocated(self%row_kind)) then
            allocate(rows(size(self%row_kind)))
            do k = 1, size(rows)
                select case (self%row_kind(k))
                case (1)
                    rows(k) = eq%pressure(self%row_psin(k))
                case (2)
                    call eq%midplane_jphi(self%row_psin(k), rows(k), rmid)
                case default
                    call flux_surface(eq, self%row_psin(k), surf)
                    rows(k) = surface_jdotb(eq, surf)
                end select
            end do
            s = [s, rows]
        end if
        if (.not. allocated(self%mse)) return
        allocate(b(3, size(self%mse)))
        do k = 1, size(self%mse)
            call mse_geometry(self%mse(k), point, coefficients, ierr, message)
            if (ierr /= 0) error stop 'axisym free boundary: '//message
            call eq%field(hypot(point(1), point(2)), point(3), bc)
            phi = atan2(point(2), point(1))
            b(:, k) = [bc(1) * cos(phi) - bc(2) * sin(phi), bc(1) * sin(phi) + bc(2) * cos(phi), bc(3)]
        end do
        call mse_angles(self%mse, b, angles, ierr, message)
        if (ierr /= 0) error stop 'axisym free boundary: '//message
        s = [s, angles]
    end function fb_predict

    logical function converged(path)
        character(*), intent(in) :: path
        character(len=32) :: key
        integer :: unit, ios, flag
        converged = .false.
        open(newunit=unit, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        read(unit, *, iostat=ios) key, flag
        close(unit)
        converged = ios == 0 .and. trim(key) == 'converged' .and. flag == 1
    end function converged

    subroutine fb_residual(self, theta, r, ok)
        class(axisym_free_boundary_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: s(:)
        call self%signals(theta, s, ok)
        if (ok) call self%rows(theta, s, r)
    end subroutine fb_residual

    subroutine fb_rows(self, theta, s, r)
        !! Whitened data rows of the signals s, then the Gaussian prior rows.
        class(axisym_free_boundary_t), intent(in) :: self
        real(dp), intent(in) :: theta(:), s(:)
        real(dp), intent(out) :: r(:)
        integer :: n, k, j
        n = size(self%data)
        r(:n) = (s - self%data) / self%sigma
        j = n
        do k = 1, size(theta)
            if (self%prior_sigma(k) <= 0) cycle
            j = j + 1
            r(j) = (theta(k) * self%scale(k) - self%prior_mean(k)) / self%prior_sigma(k)
        end do
    end subroutine fb_rows

    subroutine fb_jacobian(self, theta, jac)
        class(axisym_free_boundary_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(out) :: jac(:, :)
        type(geqdsk_plasma_t), allocatable :: eqs(:)
        real(dp), allocatable :: r0(:), rp(:), rm(:), t(:, :), h(:), current(:), pk(:), fk(:), s(:)
        real(dp) :: ip, paxis
        logical, allocatable :: ok(:), done(:), pending(:)
        logical :: ok0
        integer :: n, k, j, attempt
        if (self%cached_jacobian(theta, jac)) return
        n = size(theta)
        allocate(jac(self%n_residuals(), n), rp(self%n_residuals()), rm(self%n_residuals()), &
            done(n))
        h = [(self%fd_relative * max(abs(theta(k)), 1.0_dp), k = 1, n)]
        done = .false.
        ! Both sides of every pending column in one batch. Where a side does not
        ! converge, the step shrinks twice by 4, then one side is used.
        do attempt = 1, 3
            pending = .not. done
            t = fd_points(theta, h, done)
            call self%solve_points(t, ok, eqs, theta)
            j = 0
            do k = 1, n
                if (.not. pending(k)) cycle
                j = j + 2
                if (.not. (ok(j - 1) .and. ok(j))) cycle
                call residual_of(j - 1, rp)
                call residual_of(j, rm)
                jac(:, k) = (rp - rm) / (2 * h(k))
                done(k) = .true.
            end do
            if (all(done)) exit
            if (attempt < 3) where (.not. done) h = h / 4
        end do
        if (.not. all(done)) then
            allocate(r0(self%n_residuals()))
            call self%residual(theta, r0, ok0)
            if (.not. ok0) error stop 'axisym free boundary: no equilibrium at the point'
            j = 0
            do k = 1, n
                if (.not. pending(k)) cycle
                j = j + 2
                if (done(k)) cycle
                if (ok(j - 1)) then
                    call residual_of(j - 1, rp)
                    jac(:, k) = (rp - r0) / h(k)
                else if (ok(j)) then
                    call residual_of(j, rm)
                    jac(:, k) = (r0 - rm) / h(k)
                else
                    write(error_unit, '(A)') 'axisym free boundary: no derivative for '// &
                        trim(self%names(k))
                    error stop 'axisym free boundary: derivative solve failed'
                end if
            end do
        end if
        call self%save_jacobian(theta, jac)
    contains
        subroutine residual_of(i, r)
            integer, intent(in) :: i
            real(dp), intent(out) :: r(:)
            call self%inputs(t(:, i), current, ip, paxis, pk, fk)
            s = self%predict(eqs(i), current)
            call self%rows(t(:, i), s, r)
        end subroutine residual_of
    end subroutine fb_jacobian

    function fd_points(theta, h, done) result(t)
        !! theta + h_k e_k and theta - h_k e_k for every column k not done.
        real(dp), intent(in) :: theta(:), h(:)
        logical, intent(in) :: done(:)
        real(dp), allocatable :: t(:, :)
        integer :: k, j
        allocate(t(size(theta), 2 * count(.not. done)))
        j = 0
        do k = 1, size(theta)
            if (done(k)) cycle
            t(:, j + 1) = theta
            t(:, j + 2) = theta
            t(k, j + 1) = theta(k) + h(k)
            t(k, j + 2) = theta(k) - h(k)
            j = j + 2
        end do
    end function fd_points

    logical function fb_cached_jacobian(self, theta, jac) result(hit)
        !! The saved Jacobian when it was taken at theta with the current step
        !! and tolerance.
        class(axisym_free_boundary_t), intent(in) :: self
        real(dp), intent(in) :: theta(:)
        real(dp), allocatable, intent(inout) :: jac(:, :)
        hit = .false.
        if (.not. allocated(self%jac_theta)) return
        if (size(self%jac_theta) /= size(theta)) return
        if (any(self%jac_theta /= theta)) return
        if (self%jac_step /= self%fd_relative .or. self%jac_tolerance /= self%tolerance) return
        jac = self%jac_saved
        hit = .true.
    end function fb_cached_jacobian

    subroutine fb_save_jacobian(self, theta, jac)
        class(axisym_free_boundary_t), intent(inout) :: self
        real(dp), intent(in) :: theta(:), jac(:, :)
        self%jac_theta = theta
        self%jac_saved = jac
        self%jac_step = self%fd_relative
        self%jac_tolerance = self%tolerance
    end subroutine fb_save_jacobian

    integer function fb_n_residuals(self) result(n)
        class(axisym_free_boundary_t), intent(in) :: self
        n = size(self%data) + count(self%prior_sigma > 0)
    end function fb_n_residuals

    real(dp) function fb_log_normalization(self) result(v)
        class(axisym_free_boundary_t), intent(in) :: self
        v = -sum(log(sqrt(2 * pi) * self%sigma)) &
            - sum(log(sqrt(2 * pi) * self%prior_sigma), mask=self%prior_sigma > 0)
    end function fb_log_normalization

    logical function fb_proper_prior(self)
        class(axisym_free_boundary_t), intent(in) :: self
        fb_proper_prior = all(self%prior_sigma > 0)
    end function fb_proper_prior

    subroutine fb_draw_prior(self, rng, theta, ok)
        class(axisym_free_boundary_t), intent(in) :: self
        type(rng_t), intent(inout) :: rng
        real(dp), intent(out) :: theta(:)
        logical, intent(out) :: ok
        real(dp) :: z
        integer :: k
        ok = self%proper_prior()
        if (.not. ok) return
        do k = 1, size(theta)
            call rng_normal(rng, z)
            theta(k) = (self%prior_mean(k) + self%prior_sigma(k) * z) / self%scale(k)
        end do
    end subroutine fb_draw_prior

end module tiago_axisym_free_boundary
