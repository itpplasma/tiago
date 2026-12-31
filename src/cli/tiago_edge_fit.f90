program tiago_edge_fit
    !! Transport parameters of an edge code from probe measurements, and the
    !! signals of other plasmas predicted with them. See docs/edge-probes.md.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use tiago_edge_provider, only: EDGE_NAME
    use tiago_edge_posterior, only: edge_posterior_t, edge_options_t, edge_signal_t, &
        edge_kind, EDGE_KINDS, K_DENSITY, K_TE, K_TI, K_CURRENT, K_MACH
    use tiago_inference_engines, only: map_fit, laplace, laplace_t
    implicit none
    integer, parameter :: most = 32
    character(len=1024) :: command = '', run_dir = 'edge-runs', signals = '', output = 'edge', &
        posterior = ''
    character(len=EDGE_NAME) :: parameter(most) = ''
    real(dp) :: start(most) = 0, sd(most) = 1, ion_mass_u = 2.01355321_dp, shift_sd_m = 0, &
        gain_sd_density = 0, gain_sd_temperature = 0, gain_sd_current = 0, gain_sd_mach = 0, &
        model_share = 0, correlation_m = 0, difference = 0, tolerance = 1e-3_dp
    integer :: max_iterations = 30
    namelist /edge_fit/ command, run_dir, signals, output, posterior, parameter, start, sd, &
        ion_mass_u, shift_sd_m, gain_sd_density, gain_sd_temperature, gain_sd_current, &
        gain_sd_mach, model_share, correlation_m, difference, tolerance, max_iterations

    type(edge_posterior_t) :: model
    type(edge_options_t) :: options
    type(laplace_t) :: fit
    type(edge_signal_t), allocatable :: data(:)
    character(len=:), allocatable :: message
    character(len=1024) :: path
    real(dp), allocatable :: theta(:), y(:), cov(:, :), spread(:, :)
    integer :: unit, io, n, i, steps
    logical :: converged, ok

    if (command_argument_count() /= 1) call fail('usage: tiago_edge_fit input.nml')
    call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status='old', action='read', iostat=io)
    if (io /= 0) call fail('cannot open '//trim(path))
    read (unit, nml=edge_fit, iostat=io)
    close (unit)
    if (io /= 0) call fail(trim(path)//': cannot read namelist edge_fit')
    n = count(parameter /= '')
    if (n == 0 .or. any(parameter(:n) == '')) call fail('parameter is empty or has gaps')
    options%start = start(:n); options%sd = sd(:n)
    options%ion_mass_u = ion_mass_u; options%shift_sd = shift_sd_m
    options%gain_sd([K_DENSITY, K_TE, K_TI, K_CURRENT, K_MACH]) = [gain_sd_density, &
        gain_sd_temperature, gain_sd_temperature, gain_sd_current, gain_sd_mach]
    options%model_share = model_share; options%correlation = correlation_m
    options%difference = difference
    call read_signals(trim(signals), data)
    if (posterior /= '') call read_posterior(trim(posterior), options%start, spread)
    call model%setup(parameter(:n), trim(command), trim(run_dir), data, options, message)
    if (message /= '') call fail(message)

    allocate (theta(model%nt), source=0.0_dp)
    allocate (y(size(data)), cov(size(data), size(data)))
    if (posterior == '') then
        call map_fit(model, theta, max_iterations, steps, message, converged, tolerance)
        print '(a,a,i4,a,i4,a)', trim(message), ',', steps, ' steps,', model%provider%made, ' plasmas'
        if (.not. converged) call fail('no fit')
        call laplace(model, theta, fit)
        if (fit%info /= 0) call fail('covariance of the parameters')
        call write_posterior()
        spread = fit%cov(:n, :n)
    end if
    call model%predictive(theta, spread, y, cov, ok)
    if (.not. ok) call fail('no plasma or no derivatives at the parameters')
    call write_signals()
contains
    subroutine fail(text)
        character(len=*), intent(in) :: text
        write (error_unit, '(a)') 'tiago_edge_fit: '//text
        error stop 1
    end subroutine fail

    subroutine read_signals(file, list)
        character(len=*), intent(in) :: file
        type(edge_signal_t), allocatable, intent(out) :: list(:)
        character(len=1024) :: line
        character(len=EDGE_NAME) :: kind
        type(edge_signal_t) :: s
        integer :: in, status
        allocate (list(0))
        open (newunit=in, file=file, status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//file)
        read (in, '(a)', iostat=status) line
        if (line /= 'probe,kind,r_m,phi_rad,z_m,surface,value,error') call fail(file//': header')
        do
            read (in, '(a)', iostat=status) line
            if (status /= 0) exit
            s = edge_signal_t(); kind = ''
            read (line, *, iostat=status) s%probe, kind, s%x, s%surface, s%value, s%error
            if (status /= 0) call fail(file//': '//trim(line))
            s%kind = findloc(edge_kind == kind, .true., 1)
            if (s%kind == 0) call fail(file//': unknown kind '//trim(kind))
            list = [list, s]
        end do
        close (in)
    end subroutine read_signals

    subroutine write_posterior()
        integer :: out, j, k
        character(len=2*EDGE_NAME) :: names(size(theta))
        names(:n) = parameter(:n)
        do j = 1, size(data)
            k = model%shift_at(j)
            if (k > 0) names(k:k + 1) = [character(len=2*EDGE_NAME) :: &
                'shift_r_m '//trim(data(j)%probe), 'shift_z_m '//trim(data(j)%probe)]
            k = model%gain_at(j)
            if (k > 0) names(k) = 'gain '//trim(data(j)%probe)//' '//trim(edge_kind(data(j)%kind))
        end do
        open (newunit=out, file=trim(output)//'_posterior.csv', status='replace', action='write')
        write (out, '(a)') '# log_evidence,chi2,signals'
        write (out, '("# ",2(es23.16,","),i0)') fit%log_evidence, fit%chi2, size(data)
        write (out, '(a)') 'unknown,start,ln_change_or_shift,sd,covariance'
        do j = 1, size(theta)
            write (out, '(a,*(:,",",es23.16))') trim(names(j)), merge(options%start(min(j, n)), &
                0.0_dp, j <= n), theta(j), sqrt(fit%cov(j, j)), fit%cov(:, j)
            if (j <= n) print '(1x,a,t24,es12.4,a,f6.3)', trim(names(j)), &
                options%start(j)*exp(theta(j)), '  sd of ln', sqrt(fit%cov(j, j))
            if (j > n) print '(1x,a,t60,f9.4,a,f7.4)', trim(names(j)), theta(j), '  sd', &
                sqrt(fit%cov(j, j))
        end do
        close (out)
        print '(1x,a,f12.3)', 'log evidence', fit%log_evidence
    end subroutine write_posterior

    subroutine read_posterior(file, value, covariance)
        character(len=*), intent(in) :: file
        real(dp), intent(out) :: value(:)
        real(dp), allocatable, intent(out) :: covariance(:, :)
        character(len=65536) :: line
        character(len=EDGE_NAME) :: name
        real(dp) :: from, change, own
        integer :: in, status, j
        allocate (covariance(n, n))
        open (newunit=in, file=file, status='old', action='read', iostat=status)
        if (status /= 0) call fail('cannot open '//file)
        do j = 1, 3
            read (in, '(a)', iostat=status) line
        end do
        do j = 1, n
            read (in, '(a)', iostat=status) line
            if (status == 0) read (line, *, iostat=status) name, from, change, own, covariance(:, j)
            if (status /= 0) call fail(file//' is no result of a fit of these parameters')
            if (name /= parameter(j)) call fail(file//' is a fit of '//trim(name))
            value(j) = from*exp(change)
        end do
        close (in)
    end subroutine read_posterior

    !> Distance to the measurements in standard deviations of the errors of measurement and
    !> model, of the probes and of the parameters.
    subroutine write_signals()
        integer :: out, j, g
        real(dp) :: r(size(data)), z(size(data)), work(size(data), size(data))
        integer :: info
        external :: dpotrf, dtrsv
        open (newunit=out, file=trim(output)//'_signals.csv', status='replace', action='write')
        write (out, '(a)') 'probe,kind,r_m,phi_rad,z_m,surface,value,error,calculated,sd'
        do j = 1, size(data)
            write (out, '(a,",",a,3(",",es23.16),",",a,4(",",es23.16))') trim(data(j)%probe), &
                trim(edge_kind(data(j)%kind)), data(j)%x, trim(data(j)%surface), data(j)%value, &
                data(j)%error, y(j), sqrt(cov(j, j))
        end do
        close (out)
        r = y - data%value
        print '(1x,a)', 'distance rms in measurement errors and in all errors, points'
        do j = 1, size(data)
            g = model%group(j)
            if (g /= j) cycle
            print '(1x,a,t24,a,t36,2f8.2,i6)', trim(data(j)%probe), trim(edge_kind(data(j)%kind)), &
                sqrt(sum((r/data%error)**2, mask=model%group == g)/count(model%group == g)), &
                sqrt(sum([(r(i)**2/cov(i, i), i=1, size(data))], mask=model%group == g)/ &
                count(model%group == g)), count(model%group == g)
        end do
        ! With the parameters of another plasma this is a test, after a fit it is no longer one.
        work = cov; z = r
        call dpotrf('L', size(z), work, size(z), info)
        if (info /= 0) return
        call dtrsv('L', 'N', 'N', size(z), work, size(z), z, 1)
        if (posterior /= '') print '(1x,a,f9.2,a,i5,a)', 'chi^2 of the prediction', sum(z**2), &
            ' for', size(z), ' signals'
    end subroutine write_signals
end program
