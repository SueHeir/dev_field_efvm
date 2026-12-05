set -u
echo "=== HOST $(hostname) $(uname -m)-$(uname -s) ==="
cargo test --release -p cfd_diag; RC_RUST=$?
echo "=== RC_RUST=$RC_RUST ==="
python3 -I examples/_sweeplib/test_convergence.py; RC_PY=$?
echo "=== RC_PY=$RC_PY ==="
echo "=== TOTAL=$((RC_RUST + RC_PY)) ==="
exit $((RC_RUST + RC_PY))
