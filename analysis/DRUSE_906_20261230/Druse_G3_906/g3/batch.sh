for i in 45 37 32 50 42 53; do for b in 0.1 0.6; do echo "$i $b raw 1"; done;done|xargs -P 6 -n4 python3 fission.py
