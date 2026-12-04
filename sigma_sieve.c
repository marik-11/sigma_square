#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
int main(int argc,char**argv){
    u64 X=(u64)atof(argv[1]);
    u64 root=(u64)sqrt((double)X)+2;
    char*sv=calloc(root+1,1);
    u64*pr=malloc(sizeof(u64)*root);int np=0;
    for(u64 i=2;i<=root;i++){if(!sv[i]){pr[np++]=i;for(u64 j=i*i;j<=root;j+=i)sv[j]=1;}}
    u64 seg=1<<20;
    u64*rem=malloc(sizeof(u64)*seg),*sig=malloc(sizeof(u64)*seg);
    u64 count=0;
    for(u64 lo=1;lo<=X;lo+=seg){
        u64 hi=lo+seg-1;if(hi>X)hi=X;
        u64 n=hi-lo+1;
        for(u64 i=0;i<n;i++){rem[i]=lo+i;sig[i]=1;}
        for(int k=0;k<np;k++){
            u64 p=pr[k];
            if(p>hi)break;
            u64 st=(p-lo%p)%p;
            for(u64 i=st;i<n;i+=p){
                u64 r=rem[i],pk=1,t=1;
                while(r%p==0){r/=p;pk*=p;t+=pk;}
                rem[i]=r;sig[i]*=t;
            }
        }
        for(u64 i=0;i<n;i++){
            u64 s=sig[i];if(rem[i]>1)s*=rem[i]+1;
            u64 r=(u64)sqrtl((long double)s);
            while(r*r>s)r--;while((r+1)*(r+1)<=s)r++;
            if(r*r==s)count++;
        }
    }
    printf("%llu %llu\n",X,count);
}
