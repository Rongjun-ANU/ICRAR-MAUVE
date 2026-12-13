#!/bin/zsh
# 2026-12-12: Keep the 7000-only entry point on the shared project downloader.
# 2026-12-11: Download the mixed 7000/SFH16 products from CANFAR MAUVE project storage.
# Usage: ./vcp_v3tk_v768_7000_from_canfar.sh [--dry-run] [7000] [GALID ...]
# This selects the SFH16 mass map plus both original and SFH16 project mass logs.
exec /bin/zsh "${0:A:h}/vcp_v3tk_v768_from_canfar.sh" --7000-only "$@"
