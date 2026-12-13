// g++ -std=c++17 -O3 -ftrapv verify.cpp && ./a.out
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using I = __int128_t;
constexpr int P=400000;
constexpr I S=I(1)<<47, W=I(1)<<58, Q=I(1)<<22;
I up(I a,I b) {assert(a>=0 && b>0);return (a+b-1)/b;}
struct Case {int m,omit,cap3,cap5,k[17];};
const Case cases[]={
  {5,11,0,0,{1,1,2,3,4,4,6,8,8,10,12,12,16,16,16}},
  {5,0,1,0,{1,1,2,2,4,4,4,6,8,8,10,12,12,16,16,16}},
  {7,19,0,0,{1,1,2,2,4,4,6,8,8,10,12,12,12,16,16}},
  {7,0,2,0,{1,1,2,2,3,4,4,6,8,8,12,12,12,12,16,16}},
  {7,0,0,1,{1,1,2,2,3,4,4,6,8,8,10,12,12,16,16,16}},
  {9,37,0,0,{1,1,2,2,4,4,5,6,8,8,12,12,16,16,16}},
  {9,0,3,0,{1,1,2,2,3,4,4,6,8,8,9,12,12,16,16,16}}};
int main(){
 vector<int> primes;
 vector<bool> sieve(P+1,true);
 for(int p=2;p<=P;p++)if(sieve[p]){
    primes.push_back(p);
    if(p<=P/p)for(int k=p*p;k<=P;k+=p)sieve[k]=false;
 }
 const I N=primes.size();assert(N==33860);
 vector<int> D{1};
 for(int p:{2,3,5,7})
    for(size_t i=0;i<D.size();++i) if(p*D[i]<=P/2)D.push_back(p*D[i]);
 sort(D.begin(),D.end()); int n=D.size();
 vector<int> ind(P/2+1,-1);
 for(int i=0;i<n;i++)ind[D[i]]=i;
 vector<array<int,10>> nxt(n);
 for(int i=0;i<n;i++)for(int e=0;e<=9;e++){
    int t=(e+1)*D[i];nxt[i][e]=t>P/2?n:ind[t];assert(nxt[i][e]>=0);
 }
 cout<<"states "<<n<<"\n";
 for(auto T:cases){
    I M=Q,lo=0,hi=0,v=0,V=0;
    vector<I> H(n+1),J(n+1); // slot n holds the zero remainder
    for(int j=int(N)-1;j>=1;j--){
       I p=primes[j];if(p==T.omit)continue;
       I a=1,b=p-1, h=7*p*p-2*p+1,l=b*b*b;
       int cap=p==3?T.cap3:p==5?T.cap5:0; // 0 denotes infinity
       if(cap){
         a=h=0; b=l=1;
         for(int e=1;e<=cap;e++) {a=p*a+1;h=p*h+3*e*e+3*e+1;b*=p;l*=p;}
       }
       // A=a/b, third moment increment h/l, t=r/s, c=C/F
       I r=p<T.m?1:0,s=r?p:1, C,F;
       if(p<=59){
          int k=T.k[j-1-(T.omit && T.omit<p)];
          C=b*s;F=b*(s+r)-k*a*s;
       }else{
          int w=1;while((w+1)*(w+1)<=p)++w;
          C=100*w;F=57*w+90;
       }
       assert(0<F && F<=C && C<=2*F);
       M+=up(M*C*h,F*l);
       int top=cap ? min(cap,9):9;
       I w[10]; // upper probabilities at scale W for K_c
       w[0]=W-(W*C)/(F*p);
       I t=up(W*C,F*p);
       for(int e=1;e<=top;e++){
          w[e]=e==top?t:up(t*(p-1),p);
          t=up(t,p);
       }
       for(int i=0;i<n;i++){
          I d=D[i], L=b*(s+r)-d*a*s, K=b*s;
          I z=C*L-F*K; // kappa=K/L if z>0
          I accum=0;
          for(int e=0;e<=top;e++)accum+=H[nxt[i][e]]*w[e];
          I base=up(accum,W);
          if(z<=0){J[i]=base;continue;}
          I R=up(S*z,F*K); // positive part of c(delta-alpha)
          if(p>3600){J[i]=R+base;continue;}
          // K_kappa
          I y=up(W*K,L*p), acc=H[i]*(W-(W*K)/(L*p));
          for(int e=1;e<=top;e++){
             acc+=H[nxt[i][e]]*(e==top?y:up(y*(p-1),p));
             y=up(y,p);
          }
          I one=up(acc,W)-(z*lo*a*d)/(F*L*b);
          I two=base-(S*z)/(C*L);
          J[i]=R+max(one,two);assert(J[i]>=0);
       }
       H.swap(J);
       // The modified operator for the row with 37 absent
       I mult=(T.omit==37 && p==5)?971:1000;
       if(p==5)assert(C*(b*(s+r)-a*s)==F*b*s);
       lo+=((1000*lo+mult*S)*C*a)/(1000*F*b);
       hi+=up((1000*hi+mult*S)*C*a,1000*F*b);
       v+=(mult*S*(C*(s+r)-F*s))/(1000*F*s);
       V+=up(mult*S*(C*(s+r)-F*s),1000*F*s);
       if(T.omit==37 && p==7){
          assert(lo*(P/2)-V>=up(29*S,1000));
          for(int i=0;i<n;i++)H[i]=max(H[i],up(29*S,1000)-lo*D[i]+V);
       }
    }
    I prefix=up((hi+H[0]-v)*1000000,S);
    I tail=up(M*11900*1000000,Q*N*N*104*104*979);
    cout<<T.m<<' '<<T.omit<<' '<<T.cap3<<' '<<T.cap5
        <<" prefix "<<(long)prefix<<" tail "<<(long)tail
        <<" combined "<<(long)(prefix+tail)<<" millionths\n"<<flush;
    assert(prefix+tail<1000000);
 }
}
