// Use only the ring operators and colour coordinates from the fixed-time test.
#define REUSE_RING
#include "control.cpp"
struct Count {
    int own=0,total=0,free_events=0,free_affected=0,changes=0,changed_tags=0;
    array<int,4> exposed{},effective{};
};
int main(){
    P p{0,1,2,3}; vector<P> all;
    do {all.push_back(p);}while(next_permutation(p.begin()+1,p.end()));
    cout<<"free_A,free_B,hit_A,hit_B,t,conditional,own_inputs,own_colours,free_events,free_affected,changes,changed_tag_paths,free_A1,free_A4,free_B1,free_B4,changed_A1,changed_A4,changed_B1,changed_B4\n";
    for(P sa:all)for(P sb:all)for(P ca:all)for(P cb:all){
        int fw[16],bw[16],hit[16],unhit[16];
        for(int v=0;v<16;v++){
            int a=A(v),b=B(v);
            fw[v]=m((b?ca:sa)[a],(a?cb:sb)[b]); bw[fw[v]]=v;
            hit[v]=m(ca[a],cb[b]);unhit[hit[v]]=v;
        }
        for(int sign:{-1,1}){
            array<Count,49> tab{};
            for(int ix:{6,7,9,11,13,14,15})for(int iy:{6,7,9,11,13,14,15}){
                Ring w=init(ix,iy),z;P before=read4(w);
                P free{},affected{},changed{};
                for(int t=1;t<=48;t++){
                    if(sign>0){inter(w,z);transport(z,w,1);}
                    for(Cell &q:w){
                        int h=q.s,r=sign>0?fw[h]:bw[h];
                        if((q.a<0)!=(q.b<0)){
                            int j=q.a>=0?q.a:q.b;
                            if(j==1||j==4){
                                int k=(q.a>=0?0:2)+(j==4);
                                free[k]++;
                                affected[k]+=q.a>=0?(ca!=sa):(cb!=sb);
                                changed[k]+=r!=(sign>0?hit[h]:unhit[h]);
                            }
                        }
                        q.s=r;
                    }
                    if(sign<0){transport(w,z,-1);inter(z,w);}
                    Count &v=tab[t]; P out=read4(w); bool ok=true;
                    for(int j=0;j<4;j++){
                        bool same=out[j]==(j<2?ca:cb)[before[j]];
                        ok&=same;v.total+=same;
                        v.free_events+=free[j];v.free_affected+=affected[j];v.changes+=changed[j];
                        v.changed_tags+=changed[j]>0;
                        v.exposed[j]+=free[j]>0;v.effective[j]+=changed[j]>0;
                    }
                    v.own+=ok;
                }
            }
            for(int t=1;t<=48;t++){
                auto v=tab[t];
                cout<<text(sa)<<','<<text(sb)<<','<<text(ca)<<','<<text(cb)<<','<<t*sign<<','<<(sa!=ca || sb!=cb)<<','<<v.own<<','<<v.total<<','<<v.free_events<<','<<v.free_affected<<','<<v.changes<<','<<v.changed_tags;
                for(int k:v.exposed)cout<<','<<k;
                for(int k:v.effective)cout<<','<<k;
                cout<<'\n';
            }
        }
    }
}
