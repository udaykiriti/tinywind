! Built-in shapes and text-file shapes, turned into a grid of solid cells.
module shapes
  use lbm, only: dp
  implicit none
  private
  public :: make_shape, read_shape_file
  integer, parameter :: max_dim = 500   ! largest drawing, in characters

contains

  ! Place a shape a quarter of the way along the tunnel. `ref` returns the
  ! reference length in cells (diameter, plate length, chord or drawing height);
  ! pass 0 for the default size. `err` stays unallocated on success.
  subroutine make_shape(name, angle_deg, nx, ny, ref, solid, err)
    character(*), intent(in) :: name
    real(dp), intent(in) :: angle_deg
    integer, intent(in) :: nx, ny
    integer, intent(inout) :: ref
    logical, allocatable, intent(out) :: solid(:,:)
    character(:), allocatable, intent(out) :: err
    logical, allocatable :: cells(:,:)
    real(dp) :: a, len_x, len_y, ext_x, ext_y, dx, dy, x, y
    integer :: i, j

    allocate (solid(nx, ny), source=.false.)
    a = angle_deg * acos(-1.0_dp) / 180
    select case (name)
    case ('cylinder')
      if (ref == 0) ref = ny/8
      a = 0
      len_x = ref; len_y = ref
    case ('plate')
      if (ref == 0) ref = ny/8
      len_x = ref; len_y = max(2.0_dp, ref/12.0_dp)
    case ('airfoil')
      if (ref == 0) ref = ny/3
      len_x = ref; len_y = 0.12_dp*ref
    case default
      call read_shape_file(name, cells, err)
      if (allocated(err)) return
      ! Terminal characters are twice as tall as wide, so a row is two cells high.
      if (ref == 0) ref = 2*size(cells, 2)
      len_y = ref
      len_x = len_y * size(cells, 1) / (2.0_dp*size(cells, 2))
    end select

    ext_x = abs(len_x*cos(a)) + abs(len_y*sin(a))
    ext_y = abs(len_x*sin(a)) + abs(len_y*cos(a))
    if (ext_y > ny + 0.5_dp .or. ext_x > nx/2 - 8) then
      err = 'the shape is ' // str(nint(ext_x)) // 'x' // str(nint(ext_y)) // &
        ' cells and does not fit: the limit in this tunnel is ' // str(nx/2 - 8) // 'x' // &
        str(ny) // ' (use a smaller --size or a larger --grid)'
      return
    end if

    do j = 1, ny
      do i = 1, nx
        dx = i - nx/4
        dy = j - 0.5_dp*(ny + 1)
        ! Positive angle is nose up, that is, clockwise with the flow going right.
        x = (dx*cos(a) - dy*sin(a)) / len_x
        y = (dx*sin(a) + dy*cos(a)) / len_y
        if (abs(x) > 0.5_dp .or. abs(y) > 0.5_dp) cycle
        select case (name)
        case ('cylinder')
          solid(i, j) = x**2 + y**2 <= 0.25_dp
        case ('plate')
          solid(i, j) = .true.
        case ('airfoil')
          solid(i, j) = abs(y) <= naca(x + 0.5_dp)
        case default
          solid(i, j) = cells(min(size(cells, 1), 1 + int((x + 0.5_dp)*size(cells, 1))), &
                              min(size(cells, 2), 1 + int((0.5_dp - y)*size(cells, 2))))
        end select
      end do
    end do

    if (.not. any(solid)) then
      err = 'the shape vanished at this size; use a larger --size'
      return
    end if
    call fill_unreachable(solid)
    if (all(solid(nx, :))) &
      err = 'the shape blocks the whole tunnel, so no air can pass; use a smaller --size'
  end subroutine

  ! Half thickness of a symmetric NACA 4-digit section, as a fraction of its maximum thickness.
  pure real(dp) function naca(x)
    real(dp), intent(in) :: x
    naca = 5*(0.2969_dp*sqrt(max(x, 0.0_dp)) - 0.1260_dp*x - 0.3516_dp*x**2 &
              + 0.2843_dp*x**3 - 0.1036_dp*x**4)
  end function

  ! Make solid every cell the inflow cannot reach: hollow shapes become filled,
  ! and a shape that blocks the tunnel fills everything behind it.
  subroutine fill_unreachable(solid)
    logical, intent(inout) :: solid(:,:)
    logical, allocatable :: air(:,:)
    integer, allocatable :: stack(:,:)
    integer :: n, i, j, k, ii, jj
    integer, parameter :: di(4) = [1, -1, 0, 0], dj(4) = [0, 0, 1, -1]
    allocate (air(size(solid, 1), size(solid, 2)), source=.false.)
    allocate (stack(2, size(solid)))
    stack(:, 1) = [1, 1]     ! shapes are kept away from the first column
    air(1, 1) = .true.
    n = 1
    do while (n > 0)
      i = stack(1, n); j = stack(2, n)
      n = n - 1
      do k = 1, 4
        ii = i + di(k); jj = j + dj(k)
        if (ii < 1 .or. ii > size(solid, 1) .or. jj < 1 .or. jj > size(solid, 2)) cycle
        if (solid(ii, jj) .or. air(ii, jj)) cycle
        air(ii, jj) = .true.
        n = n + 1
        stack(:, n) = [ii, jj]
      end do
    end do
    solid = .not. air
  end subroutine

  ! Read a drawing: '#' is solid, anything else is air. The result is trimmed to
  ! the drawn part; cells(column, row) with row 1 at the top.
  subroutine read_shape_file(path, cells, err)
    character(*), intent(in) :: path
    logical, allocatable, intent(out) :: cells(:,:)
    character(:), allocatable, intent(out) :: err
    character(max_dim + 1) :: line
    character(200) :: msg
    logical :: grid(max_dim, max_dim), exists
    integer :: u, ios, n, rows, i

    inquire (file=path, exist=exists)
    if (.not. exists) then
      err = "no shape file '" // path // "' (built-in shapes: cylinder, plate, airfoil)"
      return
    end if
    inquire (file=path // '/.', exist=exists)   ! gfortran opens a directory without complaint
    if (exists) then
      err = "'" // path // "' is a directory, not a shape file"
      return
    end if
    open (newunit=u, file=path, status='old', action='read', iostat=ios, iomsg=msg)
    if (ios /= 0) then
      err = "cannot read shape file '" // path // "': " // trim(msg)
      return
    end if
    grid = .false.
    rows = 0
    do
      line = ''
      read (u, '(a)', advance='no', size=n, iostat=ios, iomsg=msg) line
      if (is_iostat_end(ios)) exit
      if (ios > 0) then
        err = "cannot read shape file '" // path // "': " // trim(msg)
        exit
      end if
      rows = rows + 1
      if (rows > max_dim .or. len_trim(line) > max_dim .or. ios == 0) then
        err = "shape file '" // path // "' is too large: the limit is " // str(max_dim) // &
          ' columns by ' // str(max_dim) // ' rows'
        exit
      end if
      do i = 1, max_dim
        grid(i, rows) = line(i:i) == '#'
      end do
    end do
    close (u)
    if (allocated(err)) return
    if (rows == 0) then
      err = "shape file '" // path // "' is empty"
    else if (.not. any(grid)) then
      err = "shape file '" // path // "' has no solid cells: draw the shape with '#'"
    else
      associate (cols => any(grid, 2), rws => any(grid, 1))
        cells = grid(findloc(cols, .true., 1):findloc(cols, .true., 1, back=.true.), &
                     findloc(rws, .true., 1):findloc(rws, .true., 1, back=.true.))
      end associate
    end if
  end subroutine

  pure function str(i) result(s)
    integer, intent(in) :: i
    character(:), allocatable :: s
    character(12) :: buf
    write (buf, '(i0)') i
    s = trim(buf)
  end function
end module
