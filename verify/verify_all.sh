#!/bin/sh
# Replays every computer check behind the bounds in ../README.md.
# Usage: sh verify_all.sh    (Python 3.8 or later, standard library only;
#                             set PYTHON=... to choose an interpreter)
# Each main checker must accept its claimed bound and reject the bound plus one.
# Each independent recomputation must run to completion (it asserts both sides
# of its cut). Each negative control alters one constant in a temporary copy of
# a checker, and that copy must fail. Exit status 0 if and only if every case
# behaves as expected. The output should equal expected_output.txt.
set -u
cd "$(dirname "$0")" || exit 2
PY=${PYTHON:-python3}
tmp=$(mktemp -d) || exit 2
trap 'rm -rf "$tmp"' EXIT
total=0
bad=0

# case WANT(pass|fail) PATTERN DIR SHOW(all|last) LABEL SCRIPT ARGS...
case_() {
  want=$1; pattern=$2; dir=$3; show=$4; label=$5; shift 5
  total=$((total+1))
  echo "[$total] $label"
  out=$(cd "$dir" && "$PY" -B $* 2>&1); rc=$?   # arguments contain no spaces
  if [ "$show" = last ]; then printf '%s\n' "$out" | tail -n 1 | sed 's/^/      /'
  else printf '%s\n' "$out" | sed 's/^/      /'; fi
  found=no
  if printf '%s\n' "$out" | grep -qF -- "$pattern"; then found=yes; fi
  if [ "$want" = pass ] && [ $rc -eq 0 ] && [ $found = yes ]; then
    echo "    ok: passed"
  elif [ "$want" = fail ] && [ $rc -ne 0 ] && [ $found = yes ]; then
    echo "    ok: failed as required (exit $rc)"
  else
    echo "    NOT AS EXPECTED: wanted $want with \"$pattern\", got exit $rc"
    bad=$((bad+1))
  fi
}

# control NAME SCRIPT SED-EXPRESSION: altered copy of SCRIPT in $tmp/NAME.
control() {
  mkdir -p "$tmp/$1"
  sed "$3" "$2" > "$tmp/$1/$2"
  if cmp -s "$2" "$tmp/$1/$2"; then
    echo "control $1: the alteration did not apply"; bad=$((bad+1))
  fi
}


echo "== Main checkers: claimed bound and bound + 1"
case_ pass "PASS 262370" . all "python3 -B verify_edge.py --edges 262370" verify_edge.py --edges 262370
case_ fail "REJECT: certificate insufficient" . all "python3 -B verify_edge.py --edges 262371" verify_edge.py --edges 262371
case_ pass "accepted: 330103" . all "python3 -B verify_blend.py --edges 330103" verify_blend.py --edges 330103
case_ fail "rejected: target exceeds the strict budget" . all "python3 -B verify_blend.py --edges 330104" verify_blend.py --edges 330104
case_ pass "accepted: 10824" . all "python3 -B verify_vertex.py --vertices 10824" verify_vertex.py --vertices 10824
case_ fail "rejected: target exceeds strict budget" . all "python3 -B verify_vertex.py --vertices 10825" verify_vertex.py --vertices 10825
echo
echo "== Independent recomputations"
case_ pass "All 4800 outer sums agree" . all "python3 -B independent_a.py" independent_a.py
case_ pass "upward rounded 3029356760" . all "python3 -B independent_b.py" independent_b.py
case_ pass "n 10825 max m 410096" . all "python3 -B independent_c.py" independent_c.py
echo
echo "== Negative controls (altered constants)"
control control1 verify_edge.py 's/^PI_LO = Q(314159,100000)$/PI_LO = Q(314160,100000)/'
case_ fail "ArithmeticError: pi" "$tmp/control1" last "verify_edge.py with the lower bound 3.14159 for pi replaced by 3.14160" verify_edge.py --edges 262370
control control2 verify_blend.py 's/^M, C, V, J = Q(795,100000)/M, C, V, J = Q(700,100000)/'
case_ fail "ArithmeticError: central maxima" "$tmp/control2" last "verify_blend.py with M = 0.00795 replaced by 0.00700 (no longer a majorant)" verify_blend.py --edges 330103
control control3 verify_vertex.py 's|Q(266,9)|Q(267,9)|'
case_ fail "rejected: target exceeds strict budget" "$tmp/control3" last "verify_vertex.py with the crossing constant 266/9 replaced by 267/9" verify_vertex.py --vertices 10824

if [ $bad -eq 0 ]; then
  echo "All $total cases behaved as expected."
  exit 0
fi
echo "$bad of $total cases did NOT behave as expected."
exit 1
