! Lattice Boltzmann solver: D2Q9, central-moment collision, pull streaming.
module lbm
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: dp, sim_t, sim_init, sim_set_flow, sim_step, sim_macros, sim_diverged, total_mass

  integer, parameter :: cx(9)  = [0, 1, -1, 0, 0, 1, -1, 1, -1]
  integer, parameter :: cy(9)  = [0, 0, 0, 1, -1, 1, -1, -1, 1]
  integer, parameter :: opp(9) = [1, 3, 2, 5, 4, 7, 6, 9, 8]
  integer, parameter :: mir(9) = [1, 2, 3, 5, 4, 8, 9, 6, 7]   ! same direction with y flipped
  real(dp), parameter :: w(9) = [16, 4, 4, 4, 4, 1, 1, 1, 1] / 36.0_dp

  type :: sim_t
    integer :: nx = 0, ny = 0
    logical :: tunnel = .true.        ! .false.: periodic in x and y
    real(dp) :: u0 = 0, nu = 0        ! inflow speed and viscosity, lattice units
    real(dp) :: fx = 0, fy = 0        ! force on the solids during the last step
    real(dp) :: rho_in = 1            ! slow average of the density at the inflow
    integer(8) :: step = 0
    logical, allocatable :: solid(:,:)     ! includes one ghost layer
    real(dp), allocatable :: f(:,:,:), g(:,:,:)
    real(dp), allocatable :: omega(:)      ! relaxation rate per column
    integer, allocatable :: link(:,:)      ! (i, j, q): the cell at (i,j) - c(q) is solid
  end type

contains

  subroutine sim_init(s, solid, nu, u0, tunnel)
    type(sim_t), intent(out) :: s
    logical, intent(in) :: solid(:,:)
    real(dp), intent(in) :: nu, u0
    logical, intent(in) :: tunnel
    integer :: i, j, q, n, pass, start
    real(dp) :: x, nu_i

    s%nx = size(solid, 1); s%ny = size(solid, 2)
    s%nu = nu; s%u0 = u0; s%tunnel = tunnel
    associate (nx => s%nx, ny => s%ny)
      allocate (s%solid(0:nx+1, 0:ny+1), s%omega(nx))
      allocate (s%f(0:nx+1, 0:ny+1, 9), s%g(0:nx+1, 0:ny+1, 9))
      s%solid = .false.
      s%solid(1:nx, 1:ny) = solid
      if (tunnel) then
        s%solid(:, 0) = s%solid(:, 1)
        s%solid(:, ny+1) = s%solid(:, ny)
      else
        s%solid(0, :) = s%solid(nx, :)
        s%solid(nx+1, :) = s%solid(1, :)
        s%solid(:, 0) = s%solid(:, ny)
        s%solid(:, ny+1) = s%solid(:, 1)
      end if

      ! Extra viscosity near the outlet damps eddies before they hit it.
      start = nx - nx/8
      do i = 1, nx
        nu_i = nu
        if (tunnel .and. i > start) then
          x = real(i - start, dp) / (nx - start)
          nu_i = nu + max(0.0_dp, 0.1_dp - nu) * x**2
        end if
        s%omega(i) = 1 / (3*nu_i + 0.5_dp)
      end do

      do pass = 1, 2
        n = 0
        do j = 1, ny
          do i = 1, nx
            if (solid(i, j)) cycle
            do q = 2, 9
              if (.not. s%solid(i - cx(q), j - cy(q))) cycle
              n = n + 1
              if (pass == 2) s%link(:, n) = [i, j, q]
            end do
          end do
        end do
        if (pass == 1) allocate (s%link(3, n))
      end do
    end associate
    ! Uniform stream with a small swirl, so that vortex shedding starts on its own.
    ! The swirl is divergence-free; otherwise it would ring between the walls as sound.
    block
      real(dp), allocatable :: ux(:,:), uy(:,:)
      real(dp), parameter :: pi = acos(-1.0_dp)
      allocate (ux(s%nx, s%ny), uy(s%nx, s%ny))
      do j = 1, s%ny
        do i = 1, s%nx
          ux(i, j) = u0 + 0.015_dp*u0 * cos(2*pi*i/s%nx) * sin(2*pi*j/s%ny) * s%nx/s%ny
          uy(i, j) = 0.03_dp*u0 * sin(2*pi*i/s%nx) * sin(pi*j/s%ny)**2
        end do
      end do
      call sim_set_flow(s, ux, uy)
    end block
  end subroutine

  ! Start from equilibrium at unit density with the given velocity.
  subroutine sim_set_flow(s, ux, uy)
    type(sim_t), intent(inout) :: s
    real(dp), intent(in) :: ux(:,:), uy(:,:)
    integer :: i, j, q
    do q = 1, 9
      s%f(:, :, q) = w(q)
      s%g(:, :, q) = w(q)
      do j = 1, s%ny
        do i = 1, s%nx
          if (.not. s%solid(i, j)) s%f(i, j, q) = feq(q, 1.0_dp, ux(i, j), uy(i, j))
        end do
      end do
    end do
    s%step = 0; s%fx = 0; s%fy = 0; s%rho_in = 1
  end subroutine

  pure real(dp) function feq(q, rho, ux, uy)
    integer, intent(in) :: q
    real(dp), intent(in) :: rho, ux, uy
    real(dp) :: cu
    cu = cx(q)*ux + cy(q)*uy
    feq = w(q) * rho * (1 + 3*cu + 4.5_dp*cu**2 - 1.5_dp*(ux**2 + uy**2))
  end function

  subroutine sim_step(s)
    type(sim_t), intent(inout) :: s
    real(dp), allocatable :: tmp(:,:,:)
    call fill_ghosts(s)
    call bounce_back(s)
    call stream_collide(s%nx, s%ny, s%omega, s%solid, s%f, s%g)
    call move_alloc(s%f, tmp)
    call move_alloc(s%g, s%f)
    call move_alloc(tmp, s%g)
    s%step = s%step + 1
  end subroutine

  subroutine fill_ghosts(s)
    type(sim_t), intent(inout) :: s
    integer :: j, q
    real(dp) :: rho, ux, u_in
    associate (f => s%f, nx => s%nx, ny => s%ny)
      if (s%tunnel) then
        ! Give way to pressure waves (u' = -c rho') instead of reflecting them,
        ! or the tunnel rings like an organ pipe. The slow average keeps the mean speed.
        rho = sum(f(1, 1:ny, :)) / ny
        s%rho_in = s%rho_in + (rho - s%rho_in) / (10*nx)
        u_in = s%u0 - (rho - s%rho_in) / sqrt(3.0_dp)
        do j = 1, ny
          ! Inflow: given velocity, density taken from the first column.
          rho = sum(f(1, j, :))
          do q = 1, 9
            if (cx(q) == 1) f(0, j, q) = feq(q, rho, u_in, 0.0_dp)
          end do
          ! Outflow: density 1, everything else copied from the last column.
          rho = sum(f(nx, j, :))
          ux = sum(f(nx, j, :)*cx) / rho
          do q = 1, 9
            if (cx(q) == -1) f(nx+1, j, q) = f(nx, j, q) &
              + feq(q, 1 - rho, ux, sum(f(nx, j, :)*cy)/rho)
          end do
        end do
        ! Frictionless side walls: mirror the first and last rows.
        do q = 1, 9
          f(:, 0, q) = f(:, 1, mir(q))
          f(:, ny+1, q) = f(:, ny, mir(q))
        end do
      else
        f(0, :, :) = f(nx, :, :)
        f(nx+1, :, :) = f(1, :, :)
        f(:, 0, :) = f(:, ny, :)
        f(:, ny+1, :) = f(:, 1, :)
      end if
    end associate
  end subroutine

  ! Halfway bounce-back. The reflected value is stored in the solid cell, where
  ! streaming will pick it up, so the main loop needs no branches. Kept serial:
  ! the list is short and the force sum then does not depend on the thread count.
  subroutine bounce_back(s)
    type(sim_t), intent(inout) :: s
    integer :: n, i, j, q
    real(dp) :: p
    s%fx = 0; s%fy = 0
    do n = 1, size(s%link, 2)
      i = s%link(1, n); j = s%link(2, n); q = s%link(3, n)
      p = s%f(i, j, opp(q))
      s%f(i - cx(q), j - cy(q), q) = p
      ! Without the resting share w the force is measured relative to still air.
      s%fx = s%fx - 2*(p - w(q))*cx(q)
      s%fy = s%fy - 2*(p - w(q))*cy(q)
    end do
  end subroutine

  ! Second-order central moments relax with the viscosity; the trace and all
  ! higher moments go straight to equilibrium. That damps the grid-scale noise
  ! that makes plain BGK blow up at low viscosity.
  subroutine stream_collide(nx, ny, omega, solid, f, g)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: omega(nx)
    logical, intent(in) :: solid(0:nx+1, 0:ny+1)
    real(dp), intent(in) :: f(0:nx+1, 0:ny+1, 9)
    real(dp), intent(inout) :: g(0:nx+1, 0:ny+1, 9)
    real(dp), parameter :: cs2 = 1/3.0_dp
    integer :: i, j
    real(dp) :: f1, f2, f3, f4, f5, f6, f7, f8, f9, rho, ux, uy, diff, kxy, keep
    real(dp) :: mxx, myy, mxy, mxxy, mxyy, mxxyy

    !$omp parallel do schedule(static) default(none) shared(nx, ny, omega, solid, f, g) &
    !$omp private(i, f1, f2, f3, f4, f5, f6, f7, f8, f9, rho, ux, uy, diff, kxy, keep) &
    !$omp private(mxx, myy, mxy, mxxy, mxyy, mxxyy)
    do j = 1, ny
      !$omp simd
      do i = 1, nx
        f1 = f(i, j, 1)
        f2 = f(i-1, j, 2);   f3 = f(i+1, j, 3)
        f4 = f(i, j-1, 4);   f5 = f(i, j+1, 5)
        f6 = f(i-1, j-1, 6); f7 = f(i+1, j+1, 7)
        f8 = f(i-1, j+1, 8); f9 = f(i+1, j-1, 9)

        rho = f1 + (f2 + f3) + (f4 + f5) + ((f6 + f7) + (f8 + f9))
        ux = ((f2 - f3) + (f6 - f7) + (f8 - f9)) / rho
        uy = ((f4 - f5) + (f6 - f7) - (f8 - f9)) / rho
        keep = 1 - omega(i)
        diff = keep * (((f2 + f3) - (f4 + f5)) / rho - ux**2 + uy**2)
        kxy = keep * (((f6 + f7) - (f8 + f9)) / rho - ux*uy)

        ! Solid cells are held at rest so that their unused values stay finite.
        rho = merge(1.0_dp, rho, solid(i, j))
        ux = merge(0.0_dp, ux, solid(i, j))
        uy = merge(0.0_dp, uy, solid(i, j))
        diff = merge(0.0_dp, diff, solid(i, j))
        kxy = merge(0.0_dp, kxy, solid(i, j))

        mxx = cs2 + 0.5_dp*diff + ux**2
        myy = cs2 - 0.5_dp*diff + uy**2
        mxy = kxy + ux*uy
        mxxy = uy*mxx + 2*ux*kxy
        mxyy = ux*myy + 2*uy*kxy
        mxxyy = cs2**2 + ux**2*(myy - uy**2) + uy**2*mxx + 4*ux*uy*kxy

        g(i, j, 1) = rho*(1 - mxx - myy + mxxyy)
        g(i, j, 2) = 0.5_dp*rho*(mxx - mxxyy + (ux - mxyy))
        g(i, j, 3) = 0.5_dp*rho*(mxx - mxxyy - (ux - mxyy))
        g(i, j, 4) = 0.5_dp*rho*(myy - mxxyy + (uy - mxxy))
        g(i, j, 5) = 0.5_dp*rho*(myy - mxxyy - (uy - mxxy))
        g(i, j, 6) = 0.25_dp*rho*(mxxyy + mxy + (mxxy + mxyy))
        g(i, j, 7) = 0.25_dp*rho*(mxxyy + mxy - (mxxy + mxyy))
        g(i, j, 8) = 0.25_dp*rho*(mxxyy - mxy - (mxxy - mxyy))
        g(i, j, 9) = 0.25_dp*rho*(mxxyy - mxy + (mxxy - mxyy))
      end do
    end do
  end subroutine

  subroutine sim_macros(s, rho, ux, uy)
    type(sim_t), intent(in) :: s
    real(dp), intent(out) :: rho(:,:), ux(:,:), uy(:,:)
    integer :: i, j
    do j = 1, s%ny
      do i = 1, s%nx
        rho(i, j) = sum(s%f(i, j, :))
        ux(i, j) = sum(s%f(i, j, :)*cx) / rho(i, j)
        uy(i, j) = sum(s%f(i, j, :)*cy) / rho(i, j)
      end do
    end do
  end subroutine

  ! True if any cell is NaN or far outside the low-speed range the method needs.
  logical function sim_diverged(s)
    type(sim_t), intent(in) :: s
    integer :: i, j
    real(dp) :: rho, jx, jy
    sim_diverged = .false.
    do j = 1, s%ny
      do i = 1, s%nx
        rho = sum(s%f(i, j, :))
        ! Written so that NaN fails the test.
        if (.not. (rho > 0.3_dp .and. rho < 3)) then
          sim_diverged = .true.
          return
        end if
        jx = sum(s%f(i, j, :)*cx); jy = sum(s%f(i, j, :)*cy)
        if (.not. (jx**2 + jy**2 < 0.25_dp*rho**2)) then
          sim_diverged = .true.
          return
        end if
      end do
    end do
  end function

  ! Mass of the fluid cells.
  real(dp) function total_mass(s)
    type(sim_t), intent(in) :: s
    integer :: i, j
    total_mass = 0
    do j = 1, s%ny
      do i = 1, s%nx
        if (.not. s%solid(i, j)) total_mass = total_mass + sum(s%f(i, j, :))
      end do
    end do
  end function
end module
