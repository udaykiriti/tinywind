#!/bin/sh
# Command-line and shape-file checks: exit code and message for each case.
bin=$1
dir=$(mktemp -d) || exit 1
trap 'rm -rf "$dir"' EXIT
failed=0

# expect CODE TEXT ARGS...
expect() {
  code=$1; text=$2; shift 2
  out=$("$bin" "$@" </dev/null 2>&1); got=$?
  case $out in *"$text"*) found=1 ;; *) found=0 ;; esac
  if [ "$got" != "$code" ] || [ $found = 0 ]; then
    echo "FAILED tinywind $*: exit $got (wanted $code), wanted '$text', got:"; echo "$out"
    failed=1
  fi
}

: > "$dir/empty.txt"
printf '   \n ...\n' > "$dir/blank.txt"
printf '%0600d\n' 0 > "$dir/wide.txt"
yes '#' | head -n 501 > "$dir/tall.txt"
yes '#' | head -n 96 > "$dir/wall.txt"                # 96 rows of 2 cells fill the tunnel
yes '#' | head -n 97 > "$dir/over.txt"
printf '####\n#  #\n#  #\n####' > "$dir/hollow.txt"    # no final newline
printf '####\r\n####\r\n####\r\n####\r\n' > "$dir/dos.txt"

expect 0 'usage: tinywind' --help
expect 2 'needs a terminal'
expect 2 "unknown option '--foo'" --foo
expect 2 'needs a value' --re
expect 2 'from 1 to 10000' --re 0
expect 2 'from 1 to 10000' --re nan
expect 2 'from 1 to 10000' --re 3,4
expect 2 'whole number' --steps 1.5 
expect 2 'whole number' --steps ''
expect 2 'whole number' --threads 0
expect 2 '480x192' --grid 480
expect 2 'grid width' --grid 10x50
expect 2 '4 million' --grid 4000x2000
expect 2 'speed or vorticity' --view heat
expect 2 'more than one shape' plate airfoil
expect 2 '--image needs --steps' --image "$dir/a.ppm"
expect 2 'nothing to a cylinder' cylinder --angle 5
expect 1 'cannot write image' --steps 1 --image "$dir/none/a.ppm"
expect 1 'no shape file' "$dir/missing.txt" --steps 1
expect 1 'is a directory' "$dir" --steps 1
expect 1 'is empty' "$dir/empty.txt" --steps 1
expect 1 'no solid cells' "$dir/blank.txt" --steps 1
expect 1 'too large' "$dir/wide.txt" --steps 1
expect 1 'too large' "$dir/tall.txt" --steps 1
expect 1 'blocks the whole tunnel' "$dir/wall.txt" --steps 1
expect 1 'does not fit' "$dir/over.txt" --steps 1
expect 1 'does not fit' airfoil --size 400 --steps 1
expect 0 'reference length 8 cells' "$dir/hollow.txt" --steps 1
expect 0 'reference length 8 cells' "$dir/dos.txt" --steps 1
for f in shapes/*.txt; do expect 0 'mean of last half' "$f" --steps 200; done
expect 0 'wrote' --steps 10 --grid 100x50 --image "$dir/a.ppm"
size=$(wc -c < "$dir/a.ppm")
[ "$size" -eq 15014 ] || { echo "FAILED image size $size, wanted 15014"; failed=1; }

[ $failed = 0 ] && echo "all command-line checks passed"
exit $failed
