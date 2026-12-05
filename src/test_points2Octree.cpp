// Tests for points2Octree(points, np_max, n_threads).
// Build: g++ -std=c++20 -O1 -g -fsanitize=address,undefined -Wall -Wextra -pthread
//            -I<src> test_points2octree.cpp -o test_points2octree
#include "octant.hpp"

#include "utils.hpp"
#include "construct.hpp"
#include <cmath>
#include <iostream>
#include <random>
#include <string>
static int fails=0,checks=0;
#define CHECK(c,m) do{++checks;if(!(c)){++fails;std::cerr<<"FAIL ["<<__LINE__<<"] "<<m<<"\n";}}while(0)
using Points=std::vector<std::pair<uint32_t,uint32_t>>;
static bool isComplete(const LinearTree&t){if(t.empty()||t.front().morton()!=0)return false;for(size_t i=0;i+1<t.size();i++)if(t[i].dld().morton()+1!=t[i+1].morton())return false;return t.back().dld()==root.dld();}
static void check(const Points& pts,size_t nMax,const std::string& name){
  std::vector<Quadrant> keys; for(auto&[x,y]:pts) keys.emplace_back(x,y,DMAX); std::sort(keys.begin(),keys.end());
  auto cnt=[&](Quadrant q){return (size_t)(std::upper_bound(keys.begin(),keys.end(),q.dld())-std::lower_bound(keys.begin(),keys.end(),q));};
  LinearTree ref=points2Octree(pts,nMax,1);
  CHECK(isComplete(ref),name<<": not complete");
  for(size_t i=0;i+1<ref.size();i++) if(!(ref[i]<ref[i+1])){CHECK(false,name<<": not strictly sorted");break;}
  for(auto&q:ref){
    size_t c=cnt(q);
    if(!(c<=nMax||q.level()==DMAX)){CHECK(false,name<<": leaf "<<q<<" has "<<c<<" > nMax points");break;}
    if(q.level()>0&&cnt(q.parent())<=nMax){CHECK(false,name<<": leaf "<<q<<" not coarsest");break;}
  }
  for(size_t p:{2,3,4,8,16,64}){ auto out=points2Octree(pts,nMax,p); CHECK(out==ref,name<<": p="<<p<<" differs from p=1 ("<<out.size()<<" vs "<<ref.size()<<" leaves)"); }
}
static uint32_t cl(double v){double s=double(1u<<DMAX);long long c=(long long)(v*s);if(c<0)c=0;if(c>=(1LL<<DMAX))c=(1LL<<DMAX)-1;return (uint32_t)c;}
int main(){
  std::mt19937_64 g(7);std::uniform_real_distribution<double>U(0,1);std::normal_distribution<double>N(0.5,0.1);
  check({},1,"no points");
  check({{0,0}},1,"one point at origin");
  {uint32_t m=(1u<<DMAX)-1; check({{m,m}},1,"one point in last cell");}
  check(Points(10,{12345,67890}),1,"10 identical points");
  check(Points(10,{12345,67890}),20,"10 identical points, nMax=20 -> root");
  for(int n:{5,100,20000}) for(size_t nMax:{1,8}){
    Points u,gs,c;
    for(int i=0;i<n;i++){u.push_back({cl(U(g)),cl(U(g))});gs.push_back({cl(N(g)),cl(N(g))});
      double a=U(g)*6.283185307;c.push_back({cl(0.5+0.3*std::cos(a)),cl(0.5+0.3*std::sin(a))});}
    std::string s=" n="+std::to_string(n)+" nMax="+std::to_string(nMax);
    check(u,nMax,"uniform"+s);check(gs,nMax,"gaussian"+s);check(c,nMax,"circle"+s);
  }
  std::cout<<(fails?"FAILURES":"ALL PASSED")<<": "<<checks-fails<<"/"<<checks<<"\n";return fails!=0;}