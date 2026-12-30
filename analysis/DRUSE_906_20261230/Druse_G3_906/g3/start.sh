(for i in 42 53;do echo "$i 0.1 raw -1";done
for s in 1 -1;do echo "42 0.1 sister $s";done) | xargs -P4 -n4 python3 fission.py >logs/break3.log 2>&1 
