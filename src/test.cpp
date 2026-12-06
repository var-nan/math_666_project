#include "octant.hpp"
#include <random>

int main(){
  // round trip
  std::mt19937_64 g(1); int bad=0;
  for(int t=0;t<100000;t++){ 
    int l=g()%(DMAX+1); uint32_t h=1u<<(DMAX-l); uint32_t m=(1u<<DMAX)/h;
    uint32_t x=(g()%m)*h,y=(g()%m)*h; Quadrant q(x,y,l);
    auto [a,b,c]=q.retrieveXYL(); 
    if(a!=x||b!=y||(int)c!=l) bad++; 
  }
  std::cout<<"roundtrip bad="<<bad<<"\n";

  Quadrant N(1u<<(DMAX-1),0u,1);  // (half,0,1)
  for(int k=0;k<4;k++){ 
    auto c=N.child(k); 
    std::cout<<"child "<<k<<": "<<c<<" | parent==N? "<<(c.parent()==N)<<" | N anc? "<<N.isAncestorOf(c)<<"\n";
  }
  std::cout<<"dld: "<<N.dld()<<"\n";

  uint32_t h=1u<<(DMAX-2); 
  Quadrant q(h,h,2);
  auto [arr,n]=q.neighbors(); 
  std::cout<<"interior neighbours: "<<n<<"\n";
  for(int i=0;i<n;i++) 
  std::cout<<"  "<<arr[i]<<"\n";
  std::cout<<"NCA(child0,child3)==N? "<<(nearestCommonAncestor(N.child(0),N.child(3))==N)<<"\n";
}