import sys
sys.path.insert(0,'raw/discovery')
import discover as d
d.run([('hit','G',w,s)for w in ['112020012','122100102','007408006','006408007','00740A006','00640A007','10A48100A','40A18100A','A401600A0','A104600A0']for s in (1,-1)],'results/affine.csv')
