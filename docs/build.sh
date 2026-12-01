#!/bin/bash
# Build the PDF user guide from user-guide.md (needs pandoc and pdflatex).
#   cd docs && ./build.sh        -> ../RBB_NA_User_Instructions.pdf
set -e
cd "$(dirname "$0")"
pandoc user-guide.md --metadata-file=metadata.yaml --metadata date="$(date +'%B %Y')" \
       --resource-path=. --pdf-engine=pdflatex -o ../RBB_NA_User_Instructions.pdf
echo "wrote RBB_NA_User_Instructions.pdf"
