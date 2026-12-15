"""Supply G E as two strings on -0+. Indexed from zero. No arbitrary time limit."""
import csv,sys
from original import obs,fillings,show,send,local
from verify import check
def fmt(s):return '{'+','.join(map(str,sorted(s)))+'}'
def write(g,e,f):
    if not (len(g)==len(e)>=3 and set(g+e)<=set('-0+')):raise ValueError('G and E require equal length n>=3 on -0+')
    w=csv.writer(f,lineterminator='\n')
    w.writerow('G E initial_G initial_E initially_stationary local_B0 history first_time last_time eventual_B essential refired mu period cycle_start_G cycle_start_E'.split())
    for x in fillings((g,e)):
        b,t,u,d,a,r,y,steps,times=check(x)
        event=' '.join('%s@%s'%(i,times[i]) for i in sorted(times,key=lambda i:(times[i],i)))
        w.writerow([g,e,*show(x),int(send(x,local(x))==x),fmt(local(x)),event,t,u,fmt(b),fmt(a),fmt(r),u+1,d,*show(y)])
if __name__=='__main__':write(sys.argv[1],sys.argv[2],sys.stdout)
