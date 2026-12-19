"""Drive the live view through a pseudo-terminal and check that it cleans up."""
import fcntl, os, pty, select, signal, struct, subprocess, sys, termios, time


def session(actions, want_code):
    """actions: list of (text to wait for, key bytes or signal to send)."""
    master, slave = pty.openpty()
    fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", 30, 100, 0, 0))
    before = termios.tcgetattr(slave)
    proc = subprocess.Popen([sys.argv[1], "--threads", "2", "--grid", "200x80"],
                            stdin=slave, stdout=slave, stderr=slave, start_new_session=True)
    data = b""

    def pump(until, seconds=20):
        nonlocal data
        end = time.time() + seconds
        start = len(data)
        while time.time() < end:
            if select.select([master], [], [], 0.05)[0]:
                data += os.read(master, 65536)
            if until(data[start:]):
                return
        raise SystemExit(f"FAILED timeout in {actions}")

    for text, send in actions:
        pump(lambda new: text in new)
        raw = termios.tcgetattr(slave)
        assert not raw[3] & (termios.ICANON | termios.ECHO), "terminal is not in raw mode"
        if isinstance(send, bytes):
            os.write(master, send)
        elif isinstance(send, tuple):
            fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", *send, 0, 0))
        else:
            proc.send_signal(send)
    pump(lambda new: proc.poll() is not None)
    while select.select([master], [], [], 0.1)[0]:
        data += os.read(master, 65536)
    assert proc.returncode == want_code, f"exit code {proc.returncode}, wanted {want_code}"
    assert termios.tcgetattr(slave) == before, "terminal settings were not restored"
    assert b"\x1b[?1049h" in data and b"\xe2\x96\x80" in data and b"\x1b[38;2;" in data
    tail = data[data.rindex(b"\x1b[?1049l") - 20:]
    assert b"\x1b[?25h" in tail, "cursor was not shown again"
    os.close(master)
    os.close(slave)


session([(b"speed", b"v"), (b"vorticity", b" "), (b"PAUSED", b"r"), (b"step 0 ", b" "),
         (b"step 40 ", (10, 40)), (b"\x1b[9;1H Re", (1, 5)), (b"\x1b[1;1H Re", b"q")], 0)
session([(b"speed", b"\x03")], 130)
for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
    session([(b"speed", sig)], 130)
print("all live-view checks passed")
