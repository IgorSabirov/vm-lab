from analysis import *
def run_ref():
    build_nodes(1601)
    scan('fine.csv',3200,1601,'A',[1.,32.])
    scan('radau.csv',1600,801,'R',[1.,32.])
if __name__=='__main__':run_ref()
