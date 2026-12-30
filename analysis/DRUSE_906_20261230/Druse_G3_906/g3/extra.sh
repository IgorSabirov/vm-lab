(for p in 53 32 45;do for a in 3.3 5;do for b in 0.12 0.48;do for w in 0.12 0.05;do echo "$p 1 $a $b $w";done; done;done;done)|xargs -P4 -n5 python3 sharp.py > logs/fast.log 2>&1 
