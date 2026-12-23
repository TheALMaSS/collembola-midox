#!/bin/bash
# Generate the MIDox HTML and check it. Needs doxygen and dot on PATH.
set -euo pipefail
cd "$(dirname "$0")"
python3 tools/check_doxygen_source_links.py
rm -rf doxygen_output; mkdir -p doxygen_output
doxygen Doxyfile > doxygen_output/doxygen_stdout.log
python3 tools/repair_doxygen_index_links.py doxygen_output
python3 tools/verify_doxygen_output.py doxygen_output
