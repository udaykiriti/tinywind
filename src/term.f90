! Raw terminal access through libc. Linux only: TIOCGWINSZ and the signal
! numbers are written out below.
module term
  use, intrinsic :: iso_c_binding
  implicit none
  private
  public :: term_is_tty, term_open, term_close, term_size, term_write, term_key
  public :: stop_requested, c_exit

  logical, volatile, protected :: stop_requested = .false.   ! set by a signal
  logical :: active = .false.
  ! struct termios is only saved and handed back, so its layout does not matter.
  integer(c_long), target :: saved(64), raw(64)

  type, bind(c) :: pollfd
    integer(c_int) :: fd
    integer(c_short) :: events, revents
  end type

  interface
    integer(c_int) function isatty(fd) bind(c)
      import; integer(c_int), value :: fd
    end function
    integer(c_int) function tcgetattr(fd, t) bind(c)
      import; integer(c_int), value :: fd; type(c_ptr), value :: t
    end function
    integer(c_int) function tcsetattr(fd, act, t) bind(c)
      import; integer(c_int), value :: fd, act; type(c_ptr), value :: t
    end function
    subroutine cfmakeraw(t) bind(c)
      import; type(c_ptr), value :: t
    end subroutine
    integer(c_int) function ioctl(fd, req, arg) bind(c)
      import; integer(c_int), value :: fd; integer(c_long), value :: req; type(c_ptr), value :: arg
    end function
    integer(c_int) function poll(fds, n, ms) bind(c)
      import; type(pollfd) :: fds; integer(c_long), value :: n; integer(c_int), value :: ms
    end function
    integer(c_size_t) function c_read(fd, buf, n) bind(c, name='read')
      import; integer(c_int), value :: fd; character(kind=c_char) :: buf(*); integer(c_size_t), value :: n
    end function
    integer(c_size_t) function c_write(fd, buf, n) bind(c, name='write')
      import; integer(c_int), value :: fd; type(c_ptr), value :: buf; integer(c_size_t), value :: n
    end function
    type(c_funptr) function c_signal(sig, handler) bind(c, name='signal')
      import; integer(c_int), value :: sig; type(c_funptr), value :: handler
    end function
    subroutine c_exit(code) bind(c, name='exit')
      import; integer(c_int), value :: code
    end subroutine
  end interface

contains

  logical function term_is_tty()
    integer(c_int) :: in, out
    in = isatty(0)
    out = isatty(1)
    term_is_tty = in /= 0 .and. out /= 0
  end function

  logical function term_open()
    integer :: i
    integer(c_int), parameter :: sigs(4) = [1, 2, 3, 15]   ! HUP INT QUIT TERM
    type(c_funptr) :: old
    term_open = tcgetattr(0, c_loc(saved)) == 0
    if (.not. term_open) return
    do i = 1, size(sigs)
      old = c_signal(sigs(i), c_funloc(on_signal))
    end do
    raw = saved
    ! Raw mode also turns Ctrl+C into an ordinary key, which term_key reports.
    call cfmakeraw(c_loc(raw))
    active = .true.
    term_open = tcsetattr(0, 0, c_loc(raw)) == 0
    ! Alternate screen, cursor off, line wrap off.
    call term_write(achar(27)//'[?1049h'//achar(27)//'[?25l'//achar(27)//'[?7l')
  end function

  ! Safe to call at any time, also when the terminal was never opened.
  subroutine term_close()
    integer(c_int) :: rc
    if (.not. active) return
    active = .false.
    call term_write(achar(27)//'[0m'//achar(27)//'[?7h'//achar(27)//'[?25h'//achar(27)//'[?1049l')
    rc = tcsetattr(0, 0, c_loc(saved))
  end subroutine

  subroutine on_signal(sig) bind(c)
    integer(c_int), value :: sig
    if (sig > 0) stop_requested = .true.
  end subroutine

  subroutine term_size(cols, rows)
    integer, intent(out) :: cols, rows
    integer(c_short), target :: ws(4)
    ws = 0
    if (ioctl(1, int(z'5413', c_long), c_loc(ws)) /= 0) ws = 0
    rows = ws(1); cols = ws(2)
    if (rows < 1 .or. cols < 1) then
      rows = 24; cols = 80
    end if
  end subroutine

  subroutine term_write(s)
    character(*), intent(in), target :: s
    integer(c_size_t) :: done, n
    done = 0
    do while (done < len(s))
      n = c_write(1, c_loc(s(done+1:done+1)), len(s) - done)
      if (n <= 0) then       ! the terminal is gone
        stop_requested = .true.
        return
      end if
      done = done + n
    end do
  end subroutine

  ! Wait up to ms milliseconds for a key. Returns NUL if there was none.
  character function term_key(ms)
    integer, intent(in) :: ms
    type(pollfd) :: p
    character(kind=c_char) :: buf(1)
    term_key = achar(0)
    p = pollfd(0, 1_c_short, 0_c_short)
    if (poll(p, 1_c_long, int(ms, c_int)) <= 0) return
    if (c_read(0, buf, 1_c_size_t) == 1) then
      term_key = buf(1)
    else
      stop_requested = .true.   ! end of input
    end if
  end function
end module
