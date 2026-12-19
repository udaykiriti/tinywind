! Colours, PPM images and terminal frames.
module render
  use, intrinsic :: iso_fortran_env, only: int8
  use lbm, only: dp, sim_t, sim_macros
  implicit none
  private
  public :: view_speed, view_vorticity, write_ppm, draw_frame

  integer, parameter :: view_speed = 1, view_vorticity = 2
  integer, parameter :: levels = 65, solid_level = levels + 1   ! odd: zero rotation gets the middle colour
  integer, parameter :: dark(3) = [12, 12, 20]
  ! Colour stops: dark blue to yellow for speed, blue-dark-red for rotation.
  integer, parameter :: stops(3, 5, 2) = reshape([ &
    15, 10, 60,   40, 70, 160,   30, 150, 140,   130, 205, 80,   253, 231, 60, &
    110, 200, 255,   30, 90, 200,   dark,   200, 60, 40,   255, 190, 90], [3, 5, 2])

contains

  pure function colour(level, view) result(rgb)
    integer, intent(in) :: level, view
    integer :: rgb(3), k
    real(dp) :: t
    if (level == solid_level) then
      rgb = 200
    else
      t = 4*real(level - 1, dp)/(levels - 1)
      k = min(int(t), 3)
      rgb = nint(stops(:, k+1, view)*(1 - (t - k)) + stops(:, k+2, view)*(t - k))
    end if
  end function

  ! Colour level of every cell, averaged down to w x h pixels (row 1 on top).
  subroutine pixels(s, ref, view, w, h, px)
    type(sim_t), intent(in) :: s
    integer, intent(in) :: ref, view, w, h
    integer, intent(out) :: px(w, h)
    real(dp), allocatable :: rho(:,:), ux(:,:), uy(:,:), val(:,:)
    integer :: i, j, i1, i2, j1, j2
    allocate (rho(s%nx, s%ny), ux(s%nx, s%ny), uy(s%nx, s%ny), val(s%nx, s%ny))
    call sim_macros(s, rho, ux, uy)
    if (view == view_speed) then
      val = sqrt(ux**2 + uy**2) / (1.6_dp*s%u0)
    else
      do j = 1, s%ny
        j1 = max(j-1, 1); j2 = min(j+1, s%ny)
        do i = 1, s%nx
          i1 = max(i-1, 1); i2 = min(i+1, s%nx)
          val(i, j) = 0.5_dp + ((uy(i2, j) - uy(i1, j))/(i2 - i1) &
                              - (ux(i, j2) - ux(i, j1))/(j2 - j1)) * ref/(10*s%u0)
        end do
      end do
    end if
    do j = 1, h
      j2 = s%ny - (j-1)*s%ny/h
      j1 = min(j2, s%ny - j*s%ny/h + 1)
      do i = 1, w
        i1 = 1 + (i-1)*s%nx/w
        i2 = max(i1, i*s%nx/w)
        ! Any solid cell makes the pixel solid, so thin shapes stay visible.
        if (any(s%solid(i1:i2, j1:j2))) then
          px(i, j) = solid_level
        else
          px(i, j) = 1 + nint((levels - 1)*min(1.0_dp, max(0.0_dp, &
            sum(val(i1:i2, j1:j2))/((i2 - i1 + 1)*(j2 - j1 + 1)))))
        end if
      end do
    end do
  end subroutine

  ! One pixel per cell, binary PPM.
  subroutine write_ppm(path, s, ref, view, err)
    character(*), intent(in) :: path
    type(sim_t), intent(in) :: s
    integer, intent(in) :: ref, view
    character(:), allocatable, intent(out) :: err
    integer, allocatable :: px(:,:)
    integer(int8), allocatable :: rgb(:,:,:)
    integer :: u, ios, i, j, c(3)
    character(40) :: head
    character(200) :: msg
    allocate (px(s%nx, s%ny), rgb(3, s%nx, s%ny))
    call pixels(s, ref, view, s%nx, s%ny, px)
    do j = 1, s%ny
      do i = 1, s%nx
        c = colour(px(i, j), view)
        rgb(:, i, j) = int(merge(c - 256, c, c > 127), int8)   ! same bits as an unsigned byte
      end do
    end do
    write (head, '(a,i0,1x,i0,a)') 'P6'//new_line('a'), s%nx, s%ny, new_line('a')//'255'//new_line('a')
    open (newunit=u, file=path, access='stream', form='unformatted', status='replace', &
          action='write', iostat=ios, iomsg=msg)
    if (ios == 0) write (u, iostat=ios, iomsg=msg) trim(head), rgb
    if (ios == 0) close (u, iostat=ios, iomsg=msg)
    if (ios /= 0) err = "cannot write image '" // path // "': " // trim(msg)
  end subroutine

  ! Half blocks give two pixels per character: foreground on top, background below.
  function draw_frame(s, ref, view, cols, rows, status) result(out)
    type(sim_t), intent(in) :: s
    integer, intent(in) :: ref, view, cols, rows
    character(*), intent(in) :: status
    character(:), allocatable :: out
    character(*), parameter :: esc = achar(27)//'['
    character(*), parameter :: half = char(226)//char(150)//char(128)
    character(19) :: fg(solid_level), bg(solid_level)
    integer, allocatable :: px(:,:)
    character(12) :: pos
    integer :: w, h, i, j, n, last_fg, last_bg
    real(dp) :: scale

    ! Keep the tunnel's proportions; the last row is for the status line.
    scale = max(real(s%nx, dp)/cols, real(s%ny, dp)/max(1, 2*(rows - 1)))
    w = min(cols, max(1, nint(s%nx/scale)))
    h = min(2*(rows - 1), max(2, 2*nint(s%ny/scale/2)))
    if (rows < 2) h = 0
    allocate (px(w, h))
    if (h > 0) call pixels(s, ref, view, w, h, px)
    do i = 1, solid_level
      write (fg(i), '(a,i3.3,2(";",i3.3),a)') esc//'38;2;', colour(i, view), 'm'
      write (bg(i), '(a,i3.3,2(";",i3.3),a)') esc//'48;2;', colour(i, view), 'm'
    end do

    allocate (character((h/2)*(w*41 + 24) + len(status) + 40) :: out)
    n = 0
    do j = 1, h, 2
      write (pos, '(a,i0,a)') esc, (j + 1)/2, ';1H'
      call put(trim(pos))
      last_fg = 0; last_bg = 0
      do i = 1, w
        if (px(i, j) /= last_fg) call put(fg(px(i, j)))
        if (px(i, j+1) /= last_bg) call put(bg(px(i, j+1)))
        last_fg = px(i, j); last_bg = px(i, j+1)
        call put(half)
      end do
      call put(esc//'0m'//esc//'K')
    end do
    write (pos, '(a,i0,a)') esc, h/2 + 1, ';1H'
    call put(trim(pos)//status(:min(len(status), cols))//esc//'J')
    out = out(:n)

  contains
    subroutine put(text)
      character(*), intent(in) :: text
      out(n+1:n+len(text)) = text
      n = n + len(text)
    end subroutine
  end function
end module
