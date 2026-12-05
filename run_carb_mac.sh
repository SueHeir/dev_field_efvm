set -uo pipefail
echo "HOST=$(hostname -s) ARCH=$(uname -m)"
tools/audit_record_provenance.sh audit_carb https://github.com/SueHeir/dev_field_efvm.git \
    bench_carbuncle c621aaa 2ff92ab
echo "MAC_CARB_RC=$?"
echo MAC_CARB_DONE
