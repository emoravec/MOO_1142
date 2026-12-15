"""Run moo1142's compare_xray_SZ_pressure_profiles_plot_cov.main() without pocomc/torch installed."""

import sys

sys.path.insert(0, "/home/jorlo/dev/moo1142/scripts")
sys.path.insert(1, "/tmp/claude-3099854/-home-jorlo-dev-WITCH/333690ab-0fbd-4933-a673-8850af8829dd/scratchpad")
import compare_xray_SZ_pressure_profiles_plot_cov as cmp  # noqa: E402
import xmm_state_noTorch  # noqa: E402

cmp.dill = xmm_state_noTorch.dill_shim
if __name__ == "__main__":
    sys.argv = ["compare_xray_SZ_pressure_profiles_plot_cov.py", *sys.argv[1:]]
    cmp.main()
