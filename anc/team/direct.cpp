// Single-sided fixed-point proof with explicit budgets for every rounding operation.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <limits>
#ifdef NDEBUG
#error Arithmetic checks must remain enabled
#endif
using U = std::uint64_t;
using Wide = unsigned __int128;
constexpr unsigned P=43, max_n=1200;
constexpr U S=U(1)<<P;
static_assert(Wide(S)*max_n*max_n < (Wide(1)<<64));
static_assert(Wide(S)*max_n*S < (Wide(1)<<127));
using Vec=std::vector<U>;

// Each product rounded down loses under one unit in the result.
// Expanding the binary powering into a tree: k leaves, k-1 internal nodes.
U pow_floor(U a, unsigned k) {
    assert(a<=S && k>0);
    if(k==1) return a;
    U x=pow_floor(a,k/2);
    x=U(Wide(x)*x>>P);
    return k%2 ? U(Wide(x)*a>>P) : x;
}
U stop(unsigned m,unsigned r,unsigned k){
    if(!r) return m*S;
    if(m<k*r) return 0; // unreachable
    return m*pow_floor((m-r)*S/m,k);
}
void certify(unsigned n,unsigned k,unsigned b){
    assert(n>=3 && n<=max_n && k>=3 && k<=n && b>=1 && b<=n/k);
    const U h=U(k)*b;
    Vec p(n+1,0),v(n+1,0);
    p[n]=S;
    U fixed=n*S;
    for(unsigned i=0;i<=b;i++){
        unsigned s=n-i;
        Wide sum=0;
        U mass=0;
        for(unsigned m=0;m<=s;m++){
            if (m<n-k*i) assert(p[m]==0);
            mass+=p[m];
            if(p[m])sum+=Wide(p[m])*stop(m,b-i,k);
        }
        assert(mass<=S && S-mass<=U(n)*k*i);
        fixed=std::min(fixed,U(sum>>P));
        if(i==b)break;
        for(unsigned j=0;j<k;j++){
            for(unsigned m=0;m<s;m++) p[m]=((s-m)*p[m]+(m+1)*p[m+1])/s;
            p[s]=0;
        }
    }
    for(unsigned m=0;m<=n-b;m++) v[m]=m*S;
    for(unsigned s=n-b+1;s<=n;s++){
        for(unsigned j=0;j<k;j++)
            for(unsigned m=s;m>0;m--) v[m]=((s-m)*v[m]+m*v[m-1])/s;
        for(unsigned m=0;m<=s;m++)
            v[m]=std::min(v[m],stop(m,b+s-n,k));
    }
    U rounded=2*U(n)*k;
    U high_fixed=fixed+rounded+U(n)*n*h+1;
    U high_adaptive=v[n]+rounded+h;
    assert(high_fixed>=v[n]);
    U lower=fixed>high_adaptive ? fixed-high_adaptive : 0;
    U upper=high_fixed-v[n];
    assert(lower<=upper && upper-lower<=2*rounded+h+U(n)*n*h+1);
    std::cout<<n<<' '<<k<<' '<<b<<' '<<lower<<' '<<upper<<' '<<S<<'\n';
}
int main(){
    unsigned n,k,b;
    while(std::cin>>n>>k>>b)certify(n,k,b);
    return std::cin.eof()?0:2;
}
