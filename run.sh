set -eu
python3 -B verify.py
python3 -B identities.py
python3 -B controls.py
python3 -B independent.py
