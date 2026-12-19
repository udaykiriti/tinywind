! Physics checks. With the argument "long": the slower cylinder study instead.
program test_physics
  use, intrinsic :: ieee_arithmetic
  use omp_lib, only: omp_set_num_threads, omp_get_num_procs
  use lbm
  use shapes
  implicit none
  real(dp), parameter :: pi = acos(-1.0_dp)
  integer :: failures = 0
  character(8) :: arg

  call omp_set_num_threads(min(4, omp_get_num_procs()))
  call get_command_argument(1, arg)
  if (arg == 'long') then
    print '(a)', 'cylinder at Re 100; unconfined flow in the literature: St about 0.164, Cd about 1.33 to 1.35'
    print '(a)', '   D  grid       blockage     St       St dev    Cd       Cd dev    Cl rms'
    ! The cylinder sits a quarter of the length from the inflow. Side walls, a near
    ! inflow and the staircase edge all raise the drag, so the limits are one-sided.
    call shedding(20, 800, 160, 200, 0.164_dp, 0.190_dp, 1.34_dp, 1.75_dp)
    call shedding(20, 800, 400, 200, 0.160_dp, 0.172_dp, 1.30_dp, 1.50_dp)
    call shedding(20, 800, 640, 200, 0.160_dp, 0.172_dp, 1.30_dp, 1.50_dp)
    call shedding(30, 900, 600, 200, 0.160_dp, 0.172_dp, 1.30_dp, 1.50_dp)
  else
    call closed_box()
    call shear_wave(0.1_dp)
    call shear_wave(0.005_dp)
    call channel_decay(0.1_dp)
    call channel_decay(0.005_dp)
    call threads_agree()
    call divergence()
    call steady_cylinder()
    print '(a)', '   D  grid       blockage     St       St dev    Cd       Cd dev    Cl rms'
    call shedding(16, 320, 160, 150, 0.16_dp, 0.20_dp, 1.2_dp, 1.7_dp)
  end if
  if (failures > 0) then
    print '(i0,a)', failures, ' check(s) FAILED'
    error stop 1
  end if
  print '(a)', 'all physics checks passed'

contains

  subroutine check(name, value, lo, hi)
    character(*), intent(in) :: name
    real(dp), intent(in) :: value, lo, hi
    logical :: ok
    ok = value >= lo .and. value <= hi
    if (.not. ok) failures = failures + 1
    print '(a,a,t58,es12.4,a,es10.2,a,es10.2)', merge('ok    ', 'FAILED', ok), ' '//name, &
      value, '   allowed ', lo, ' to ', hi
  end subroutine

  ! Walls on all sides and a block inside: no mass may appear or vanish.
  subroutine closed_box()
    type(sim_t) :: s
    logical :: solid(60, 50)
    real(dp) :: ux(60, 50), uy(60, 50), m0
    integer :: i, j, n
    solid = .false.
    solid([1, 60], :) = .true.; solid(:, [1, 50]) = .true.
    solid(20:30, 15:22) = .true.
    call sim_init(s, solid, 0.01_dp, 0.1_dp, .false.)
    do j = 1, 50
      do i = 1, 60
        ux(i, j) = 0.1_dp*sin(2*pi*j/50)
        uy(i, j) = -0.1_dp*sin(2*pi*i/60)
      end do
    end do
    call sim_set_flow(s, ux, uy)
    m0 = total_mass(s)
    do n = 1, 5000
      call sim_step(s)
    end do
    call check('closed box, 5000 steps: relative mass change', abs(total_mass(s)/m0 - 1), 0.0_dp, 1e-11_dp)
  end subroutine

  ! u = U sin(ky) in a periodic box decays as exp(-nu k^2 t).
  subroutine shear_wave(nu)
    real(dp), intent(in) :: nu
    call decay('periodic shear wave', nu, .false.)
  end subroutine

  ! u = U sin(pi y/H) between two no-slip walls decays as exp(-nu (pi/H)^2 t).
  ! Unlike the periodic wave this depends on where bounce-back puts the wall.
  subroutine channel_decay(nu)
    real(dp), intent(in) :: nu
    call decay('decaying channel flow', nu, .true.)
  end subroutine

  subroutine decay(name, nu, walls)
    character(*), intent(in) :: name
    real(dp), intent(in) :: nu
    logical, intent(in) :: walls
    integer, parameter :: nx = 8, h = 40
    type(sim_t) :: s
    logical :: solid(nx, h + merge(1, 0, walls))
    real(dp), dimension(size(solid, 1), size(solid, 2)) :: rho, ux, uy, u_ref
    real(dp) :: k
    integer :: j, n, steps
    character(40) :: label
    solid = .false.
    if (walls) solid(:, h+1) = .true.    ! periodic, so this is both walls
    k = merge(pi, 2*pi, walls) / h
    steps = nint(1/(nu*k**2))
    do j = 1, size(ux, 2)
      u_ref(:, j) = merge(0.0_dp, 0.05_dp*sin(k*(j - 0.5_dp)), solid(1, j))
    end do
    uy = 0
    call sim_init(s, solid, nu, 0.05_dp, .false.)
    call sim_set_flow(s, u_ref, uy)
    do n = 1, steps
      call sim_step(s)
    end do
    call sim_macros(s, rho, ux, uy)
    u_ref = u_ref*exp(-nu*k**2*steps)
    write (label, '(a,f6.4,a)') ' nu=', nu, ': max error / peak'
    call check(name//trim(label), maxval(abs(ux - u_ref))/maxval(u_ref), 0.0_dp, 0.01_dp)
  end subroutine

  subroutine setup(s, name, re, d, nx, ny, angle)
    type(sim_t), intent(out) :: s
    character(*), intent(in) :: name
    real(dp), intent(in) :: re, angle
    integer, intent(in) :: d, nx, ny
    logical, allocatable :: solid(:,:)
    character(:), allocatable :: err
    real(dp) :: u0
    integer :: ref
    ref = d
    call make_shape(name, angle, nx, ny, ref, solid, err)
    if (allocated(err)) error stop 'test shape rejected'
    u0 = min(0.1_dp, 0.1_dp*re/d)
    call sim_init(s, solid, u0*d/re, u0, .true.)
  end subroutine

  subroutine threads_agree()
    type(sim_t) :: a, b
    integer :: n
    call setup(a, 'airfoil', 500.0_dp, 40, 200, 80, 10.0_dp)
    call setup(b, 'airfoil', 500.0_dp, 40, 200, 80, 10.0_dp)
    call omp_set_num_threads(1)
    do n = 1, 1000
      call sim_step(a)
    end do
    call omp_set_num_threads(4)
    do n = 1, 1000
      call sim_step(b)
    end do
    call omp_set_num_threads(min(4, omp_get_num_procs()))
    call check('1 and 4 threads: largest difference', maxval(abs(a%f(1:200, 1:80, :) - b%f(1:200, 1:80, :))) &
      + abs(a%fx - b%fx) + abs(a%fy - b%fy), 0.0_dp, 0.0_dp)
  end subroutine

  subroutine divergence()
    type(sim_t) :: s
    real(dp) :: keep
    call setup(s, 'cylinder', 100.0_dp, 10, 100, 40, 0.0_dp)
    call check('healthy flow reported as diverged', merge(1.0_dp, 0.0_dp, sim_diverged(s)), 0.0_dp, 0.0_dp)
    keep = s%f(70, 20, 2)
    s%f(70, 20, 2) = 1.5_dp
    call check('too fast cell reported as diverged', merge(1.0_dp, 0.0_dp, sim_diverged(s)), 1.0_dp, 1.0_dp)
    s%f(70, 20, 2) = keep
    call ieee_set_halting_mode(ieee_invalid, .false.)   ! for the trapping build
    s%f(70, 20, 2) = ieee_value(keep, ieee_quiet_nan)
    call check('NaN reported as diverged', merge(1.0_dp, 0.0_dp, sim_diverged(s)), 1.0_dp, 1.0_dp)
    call ieee_set_flag(ieee_invalid, .false.)
  end subroutine

  subroutine steady_cylinder()
    type(sim_t) :: s
    real(dp) :: cd, cl
    integer :: n
    call setup(s, 'cylinder', 20.0_dp, 16, 320, 160, 0.0_dp)
    cd = 0; cl = 0
    do n = 1, 16000
      call sim_step(s)
      if (n > 8000) then
        cd = cd + 2*s%fx/(s%u0**2*16)/8000
        cl = cl + 2*s%fy/(s%u0**2*16)/8000
      end if
    end do
    call check('cylinder Re 20: size of mean lift coefficient', abs(cl), 0.0_dp, 1e-3_dp)
    ! Unconfined value is about 2.0 to 2.1; 10 % blockage raises it.
    call check('cylinder Re 20: drag coefficient', cd, 2.0_dp, 2.6_dp)
  end subroutine

  ! Run for `times` flow times D/U and measure over the second half.
  subroutine shedding(d, nx, ny, times, st_lo, st_hi, cd_lo, cd_hi)
    integer, intent(in) :: d, nx, ny, times
    real(dp), intent(in) :: st_lo, st_hi, cd_lo, cd_hi
    type(sim_t) :: s
    real(dp), allocatable :: cl(:)
    real(dp) :: cd, st, mean, first, last, t
    integer :: n, m, steps, crossings
    logical :: ok
    call setup(s, 'cylinder', 100.0_dp, d, nx, ny, 0.0_dp)
    steps = nint(times*d/s%u0)
    m = steps/2
    allocate (cl(m))
    cd = 0
    do n = 1, steps
      call sim_step(s)
      if (n > steps - m) then
        cd = cd + 2*s%fx/(s%u0**2*d)/m
        cl(n - steps + m) = 2*s%fy/(s%u0**2*d)
      end if
    end do
    mean = sum(cl)/m
    cl = cl - mean
    ! Frequency from the first to the last upward zero crossing of the lift.
    crossings = 0; first = 0; last = 0
    do n = 2, m
      if (cl(n-1) < 0 .and. cl(n) >= 0) then
        t = n - cl(n)/(cl(n) - cl(n-1))
        if (crossings == 0) first = t
        last = t
        crossings = crossings + 1
      end if
    end do
    st = 0
    if (crossings > 1) st = (crossings - 1)/(last - first) * d/s%u0
    ok = st >= st_lo .and. st <= st_hi .and. cd >= cd_lo .and. cd <= cd_hi .and. abs(mean) < 0.05_dp
    if (.not. ok) failures = failures + 1
    print '(i4,i6,a,i0,t20,f6.1,a,f9.4,f8.1,a,f9.3,f8.1,a,f9.3,3x,a)', d, nx, 'x', ny, &
      100.0_dp*d/ny, ' %', st, 100*(st/0.164_dp - 1), ' %', cd, 100*(cd/1.34_dp - 1), ' %', &
      sqrt(sum(cl**2)/m), merge('ok    ', 'FAILED', ok)
  end subroutine
end program
