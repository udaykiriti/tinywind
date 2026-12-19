program tinywind
  use, intrinsic :: iso_fortran_env, only: error_unit, int64
  use omp_lib, only: omp_get_max_threads, omp_get_num_procs, omp_set_num_threads
  use lbm
  use shapes
  use render
  use term
  implicit none

  ! Slow enough for the method's low-Mach limit, fast enough to watch.
  real(dp), parameter :: u_max = 0.1_dp, nu_max = 0.1_dp
  integer, parameter :: steps_per_frame = 20, frame_ms = 33

  character(:), allocatable :: shape, image, err
  integer :: nx = 480, ny = 192, ref = 0, threads = 0, steps = 0, view = view_speed
  real(dp) :: re = 200, angle = 0, u0, blockage
  logical :: angle_set = .false.
  logical, allocatable :: solid(:,:)
  type(sim_t) :: sim

  call parse_args()
  ! Never take the whole machine by default; a lower OMP_NUM_THREADS still counts.
  if (threads == 0) threads = min(4, omp_get_max_threads())
  call omp_set_num_threads(threads)
  if (steps == 0) then
    if (.not. term_is_tty()) &
      call fail('the live view needs a terminal; use --steps N [--image FILE] instead', 2)
  end if

  if (.not. angle_set) then
    if (shape == 'plate') angle = 90
    if (shape == 'airfoil') angle = 10
  end if
  call make_shape(shape, angle, nx, ny, ref, solid, err)
  if (allocated(err)) call fail(err, 1)
  blockage = count(any(solid, 1)) / real(ny, dp)
  ! The air speeds up beside the shape, so u_max applies to the gap. Very viscous
  ! flow needs a slower stream still, to keep the viscosity in range.
  u0 = min(u_max*(1 - blockage), re*nu_max/ref)
  call start()
  if (steps > 0) then
    call run_headless()
  else
    call run_live()
  end if

contains

  subroutine start()
    call sim_init(sim, solid, u0*ref/re, u0, .true.)
  end subroutine

  subroutine run_headless()
    integer :: n, u, ios
    integer(int64) :: t0, t1, rate
    real(dp) :: cd, cl, sum_cd, sum_cl
    character(200) :: msg
    logical :: existed
    if (allocated(image)) then
      ! Find out now, not after a long run, whether the image can be written.
      inquire (file=image, exist=existed)
      open (newunit=u, file=image, position='append', action='write', iostat=ios, iomsg=msg)
      if (ios /= 0) call fail("cannot write image '" // image // "': " // trim(msg), 1)
      if (existed) then
        close (u)
      else
        close (u, status='delete')
      end if
    end if
    print '(a,a,a,i0,a,i0,a,i0,a,a,a)', 'shape ', shape, '  grid ', nx, 'x', ny, &
      '  reference length ', ref, ' cells  angle ', num(angle), ' deg'
    print '(a,a,a,a,a,i0)', 'Re ', num(re), '  blockage ', &
      num(100*blockage), ' %  threads ', threads
    sum_cd = 0; sum_cl = 0
    call system_clock(t0, rate)
    do n = 1, steps
      call sim_step(sim)
      if (n > steps/2) then
        call coefficients(cd, cl)
        sum_cd = sum_cd + cd; sum_cl = sum_cl + cl
      end if
      if (mod(n, 100) == 0 .or. n == steps) then
        if (sim_diverged(sim)) call fail_diverged()
      end if
    end do
    call system_clock(t1)
    call coefficients(cd, cl)
    print '(a,i0,a,f0.1)', 'steps ', steps, '  million cell updates per second ', &
      real(nx, dp)*ny*steps / max(1e-9_dp, real(t1 - t0, dp)/rate) / 1e6_dp
    print '(a,f9.4,a,f9.4)', 'last step          Cd ', cd, '  Cl ', cl
    print '(a,f9.4,a,f9.4)', 'mean of last half  Cd ', sum_cd/(steps - steps/2), &
      '  Cl ', sum_cl/(steps - steps/2)
    if (allocated(image)) then
      call write_ppm(image, sim, ref, view, err)
      if (allocated(err)) call fail(err, 1)
      print '(a,a)', 'wrote ', image
    end if
  end subroutine

  subroutine run_live()
    logical :: paused, quit, interrupted
    integer :: k, cols, rows
    integer(int64) :: t0
    real(dp) :: cd, cl
    character(200) :: status
    character :: key
    paused = .false.; quit = .false.; interrupted = .false.
    if (.not. term_open()) call fail('cannot set up the terminal', 1)
    do while (.not. (quit .or. interrupted))
      call system_clock(t0)
      if (.not. paused) then
        do k = 1, steps_per_frame
          call sim_step(sim)
          if (ms_since(t0) > 100) exit    ! keep the keys responsive on big grids
        end do
        if (sim_diverged(sim)) call fail_diverged()
      end if
      call term_size(cols, rows)
      call coefficients(cd, cl)
      write (status, '(a,a,a,i0,a,f7.3,a,f7.3,a)') ' Re ', num(re), '  step ', sim%step, &
        '  Cd', cd, '  Cl', cl, '  '//trim(merge('speed    ', 'vorticity', view == view_speed))// &
        trim(merge(' PAUSED', '       ', paused))//'  q quit  space pause  v view  r reset'
      call term_write(draw_frame(sim, ref, view, cols, rows, trim(status)))
      key = term_key(max(1, frame_ms - ms_since(t0)))
      do while (key /= achar(0))
        select case (key)
        case ('q', 'Q'); quit = .true.
        case (achar(3)); interrupted = .true.    ! Ctrl+C
        case (' '); paused = .not. paused
        case ('v', 'V'); view = 3 - view
        case ('r', 'R'); call start()
        end select
        key = term_key(0)
      end do
      if (stop_requested) interrupted = .true.
    end do
    call term_close()
    if (interrupted) call c_exit(130)
  end subroutine

  ! One decimal, with the leading zero that f0.1 drops.
  function num(x) result(s)
    real(dp), intent(in) :: x
    character(:), allocatable :: s
    character(20) :: buf
    write (buf, '(f20.1)') x
    s = trim(adjustl(buf))
  end function

  integer function ms_since(t0)
    integer(int64), intent(in) :: t0
    integer(int64) :: t, rate
    call system_clock(t, rate)
    ms_since = int((t - t0)*1000/rate)
  end function

  subroutine coefficients(cd, cl)
    real(dp), intent(out) :: cd, cl
    cd = 2*sim%fx / (u0**2*ref)
    cl = 2*sim%fy / (u0**2*ref)
  end subroutine

  subroutine fail_diverged()
    character(20) :: n
    write (n, '(i0)') sim%step
    call fail('the simulation diverged by step ' // trim(n) // &
      '; try a lower --re or a smaller --size', 1)
  end subroutine

  subroutine fail(msg, code)
    character(*), intent(in) :: msg
    integer, intent(in) :: code
    call term_close()
    write (error_unit, '(a)') 'tinywind: ' // msg
    call c_exit(code)
  end subroutine

  subroutine parse_args()
    integer :: i, x
    character(:), allocatable :: arg, val
    i = 1
    do while (i <= command_argument_count())
      arg = get_arg(i)
      i = i + 1
      val = ''
      select case (arg)
      case ('-h', '--help')
        call usage()
        call c_exit(0)
      case ('--re', '--angle', '--size', '--grid', '--threads', '--steps', '--image', '--view')
        if (i > command_argument_count()) call fail(arg // ' needs a value (see --help)', 2)
        val = get_arg(i)
        i = i + 1
      end select
      select case (arg)
      case ('--re'); re = to_real(arg, val, 1.0_dp, 10000.0_dp)
      case ('--angle'); angle = to_real(arg, val, -180.0_dp, 180.0_dp); angle_set = .true.
      case ('--size'); ref = to_int(arg, val, 8, 2000)
      case ('--threads'); threads = to_int(arg, val, 1, omp_get_num_procs())
      case ('--steps'); steps = to_int(arg, val, 1, 100000000)
      case ('--image')
        if (val == '') call fail('--image needs a file name', 2)
        image = val
      case ('--grid')
        x = index(val, 'x')
        if (x == 0) call fail("--grid must look like 480x192, not '" // val // "'", 2)
        nx = to_int('--grid width', val(:x-1), 64, 4000)
        ny = to_int('--grid height', val(x+1:), 32, 2000)
        ! shortcut: whole grid in memory at about 150 bytes a cell, raise if 600 MB is too little
        if (nx*ny > 4000000) call fail('--grid is limited to 4 million cells', 2)
      case ('--view')
        select case (val)
        case ('speed'); view = view_speed
        case ('vorticity'); view = view_vorticity
        case default; call fail("--view must be speed or vorticity, not '" // val // "'", 2)
        end select
      case default
        if (index(arg, '-') == 1) call fail("unknown option '" // arg // "' (see --help)", 2)
        if (allocated(shape)) call fail("more than one shape given: '" // shape // "' and '" // arg // "'", 2)
        if (arg == '') call fail('the shape name is empty', 2)
        shape = arg
      end select
    end do
    if (.not. allocated(shape)) shape = 'cylinder'
    if (allocated(image) .and. steps == 0) call fail('--image needs --steps N', 2)
    if (shape == 'cylinder' .and. angle_set) call fail('--angle does nothing to a cylinder', 2)
  end subroutine

  function get_arg(i) result(a)
    integer, intent(in) :: i
    character(:), allocatable :: a
    integer :: n
    call get_command_argument(i, length=n)
    allocate (character(n) :: a)
    call get_command_argument(i, a)
  end function

  ! The character check comes first because Fortran also reads things like "3,4" and "2*5".
  integer function to_int(name, val, lo, hi)
    character(*), intent(in) :: name, val
    integer, intent(in) :: lo, hi
    integer :: ios
    character(80) :: range
    to_int = 0
    ios = verify(val, '0123456789')
    if (len(val) == 0 .or. len(val) > 9) ios = 1
    if (ios == 0) read (val, '(i9)', iostat=ios) to_int
    if (ios == 0) then
      if (to_int >= lo .and. to_int <= hi) return
    end if
    write (range, '(i0,a,i0)') lo, ' to ', hi
    call fail(name // ' must be a whole number from ' // trim(range) // ", not '" // val // "'", 2)
  end function

  real(dp) function to_real(name, val, lo, hi)
    character(*), intent(in) :: name, val
    real(dp), intent(in) :: lo, hi
    integer :: ios
    character(80) :: range
    to_real = 0
    ios = verify(val, '+-.0123456789')
    if (scan(val, '0123456789') == 0 .or. len(val) > 30 .or. scan(val, '+-', back=.true.) > 1) ios = 1
    if (ios == 0) read (val, '(f30.0)', iostat=ios) to_real
    if (ios == 0) then
      if (to_real >= lo .and. to_real <= hi) return
    end if
    write (range, '(i0,a,i0)') nint(lo), ' to ', nint(hi)
    call fail(name // ' must be a number from ' // trim(range) // ", not '" // val // "'", 2)
  end function

  subroutine usage()
    print '(a)', &
      'tinywind: a 2D wind tunnel in the terminal', &
      '', &
      'usage: tinywind [SHAPE] [options]', &
      '', &
      "SHAPE is cylinder (default), plate, airfoil, or a text file where '#' is solid.", &
      '', &
      '  --re N           Reynolds number, 1 to 10000 (default 200)', &
      '  --angle DEG      angle of attack, nose up (airfoil 10, plate 90, file 0)', &
      '  --size N         diameter, chord, plate length or drawing height in cells', &
      '  --grid WxH       tunnel size in cells (default 480x192)', &
      '  --view NAME      speed (default) or vorticity', &
      '  --threads N      default: at most 4', &
      '  --steps N        run N steps without the live view and print the coefficients', &
      '  --image FILE     with --steps: save the last state as a PPM image', &
      '  -h, --help       show this help', &
      '', &
      'keys: q or Ctrl+C quit, space pause, v switch view, r reset'
  end subroutine
end program
