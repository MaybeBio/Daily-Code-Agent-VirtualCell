#!/usr/bin/env python3
"""Compatibility entry for the verified query-to-key Fig. 6d analysis.

Supply --hesc-json-dir from the Fig. 6c calculation, plus --trajectory-root or
--input-bundle and a new --outdir. Legacy --use-hesc-reference is unsupported:
its hard-coded reverse-direction hESC values must never enter the primary plot.
"""
from run_fig06d_query_to_key import main

if __name__ == '__main__':
    main()
