// Tests for makeBalanceBlocks + localBalance (steps 2-3).
#include "octant.hpp"
#include "balance_parallel.hpp"
#include "balance.hpp"
#include "io.hpp"

#include <iostream>
static int fails=0,checks=0;
#define CHECK(c,m) do{++checks;if(!(c)){++fails;std::cerr<<"FAIL ["<<__LINE__<<"] "<<m<<"\n";}}while(0)
static bool completeIn(const LinearTree&t,size_t lo,size_t hi,Quadrant b){
  if(lo>=hi||t[lo].morton()!=b.morton())return false;
  for(size_t i=lo;i+1<hi;i++) if(t[i].dld().morton()+1!=t[i+1].morton())return false;
  return t[hi-1].dld()==b.dld();}
int main(){
  for(int s=1;s<=12;s++){
    Points pts=(s%3==0)?uniformPoints(3000,s):(s%3==1)?gaussianPoints(3000,0.05,s):circlePoints(3000,0.3,0,s);
    LinearTree tree=points2Octree(pts,1,1);
    LinearTree finalRef=bruteForceBalance(tree);
    for(size_t p:{1,2,3,4,8}){
      std::string nm="set "+std::to_string(s)+" p="+std::to_string(p);
      // blocks
      auto blocks=makeBalanceBlocks(tree,p);
      bool ok=!blocks.empty()&&blocks.front().lo==0&&blocks.back().hi==tree.size();
      for(size_t i=0;i<blocks.size();i++){
        ok=ok&&completeIn(tree,blocks[i].lo,blocks[i].hi,blocks[i].q);
        if(i+1<blocks.size()) ok=ok&&blocks[i].hi==blocks[i+1].lo&&blocks[i].q<blocks[i+1].q;
      }
      CHECK(ok,nm<<": blocks do not tile the tree / leaves not exactly inside blocks");
      // local balance
      auto r=localBalance(tree,p);
      CHECK(r.owner.size()==r.tree.size(),nm<<": owner size");
      bool blk=r.blocks.size()==blocks.size()&&r.blocks.back().hi==r.tree.size();
      for(size_t i=0;blk&&i<r.blocks.size();i++){
        auto&b=r.blocks[i];
        blk=completeIn(r.tree,b.lo,b.hi,b.q);
        LinearTree sub(r.tree.begin()+b.lo,r.tree.begin()+b.hi);
        LinearTree in(tree.begin()+blocks[i].lo,tree.begin()+blocks[i].hi);
        blk=blk&&(sub==balanceSubtree(b.q,in));
      }
      CHECK(blk,nm<<": a block's output is not its balanceSubtree result");
      // finishing with a global brute-force pass must give the unique balanced tree
      CHECK(bruteForceBalance(r.tree)==finalRef,nm<<": local + global fix != balance of input");
    }
  }
  std::cout<<(fails?"FAILURES":"ALL PASSED")<<": "<<checks-fails<<"/"<<checks<<"\n";return fails!=0;}