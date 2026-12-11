// Independent checks for the December 6, 2026 Householder manuscript.
// Standalone: node householder-independent-check.js
// No libraries or author-supplied files. All matrix arithmetic is BigInt.
"use strict";
function ok(b) { if (!b) throw new Error("check failed"); }
function dot(a,b) { return a.reduce((s,x,i)=>s+x*b[i],0n); }
const sum=a=>a.reduce((s,x)=>s+x,0n);
function H(v) {
  const c=dot(v,v);
  return v.map((a,i)=>v.map((b,j)=>(i===j?c:0n)-2n*a*b));
}
function verifyMagic(M) {
  const n=M.length,g=dot(M[0],M[0]); ok(g>0n);
  for(let i=0;i<n;i++) for(let j=0;j<=i;j++)
    ok(dot(M[i],M[j])===(i===j?g:0n));
  for(let col of [i=>i,i=>n-1-i])
    ok(sum(M.map((r,i)=>r[col(i)]**2n))===g);
  ok(new Set(M.flat().map(x=>x*x)).size===n*n);
  return g;
}
const seven=[
  [-168,-294,-275,-134,-20,42,-46],[88,-307,166,158,230,-22,68],
  [56,98,-62,-109,314,-14,-292],[180,-146,130,-54,-242,-45,-280],
  [-118,24,-34,312,-36,260,-175],[142,18,-256,234,-27,-266,-16],
  [-327,4,148,52,-6,-264,-106]].map(r=>r.map(BigInt));
ok(verifyMagic(seven)===461n**2n);
console.log("Printed order 7: Gram, diagonals and 49 distinct squares pass.");
// Worked order-17 example; four signed cycles, middle coordinate 21.
{
 const n=17,X=[125,-83,47,73],Y=[5,7,17,27],q=Array(n),v=Array(n);
 v[8]=21n;q[8]=8;
 for(let a=0;a<4;a++) {
   const cycle=[2*a,2*a+1,16-2*a,15-2*a], b=[X[a],Y[a],-X[a],-Y[a]];
   cycle.forEach((i,j)=>{v[i]=BigInt(b[j]);q[i]=cycle[(j+1)%4];});
 }
 const h=H(v),cols=v.map((_,j)=>sum(h.map(row=>row[j])));
 const M=h.map(row=>q.map(j=>17n*row[j]-2n*cols[j]));
 ok(verifyMagic(M)===1066393n**2n);
 console.log("Additional order 17: Gram, diagonals and 289 distinct squares pass.");
}
// Fixed slots from Table 1 (simultaneously relabelled); multiply v by
// 5,1,15,8 respectively to remove fractions. A common scaling of v
// multiplies every cell by the same nonzero square.
const fixed=[[2,5,-8,-5],[1],[5,15,-25,-15,30,18,45,-30,-18,-45],
  [8,24,15,40,-24,-15,-40]], scale=[5,1,15,8];
const z=()=>Array(8).fill(0), points=[z()];
for(let i=0;i<8;i++){
 for(let sign of [-1,1]) {let p=z();p[i]=sign;points.push(p);}
 for(let j=0;j<i;j++) {let p=z();p[i]=p[j]=1;points.push(p);}
}
const two=[[17,3,37,23,41,11,29,19],[7,-23,11,29,-19,3,31,-5]];
function data(r,pt) {
 const v=fixed[r].slice();
 for(let i=0;i<8;i+=2){
  const a=scale[r]*pt[i], b=scale[r]*pt[i+1];v.push(a,b,-a,-b);
 }
 const h=H(v.map(BigInt)), offsets=v.map((_,j)=>-2n*sum(h.map(row=>row[j])));
 // Each restricted cell is A_ij(N)=N*h_ij - 2*sum_l h_lj, with N formal.
 return [h.flat(),v.flatMap(()=>offsets)];
}
function scan(r,pts) {
 const tables=pts.map(p=>data(r,p)), cells=tables[0][0].length;
 const roots=new Set(); let comparisons=0;
 for(let i=0;i<cells;i++) for(let j=0;j<i;j++) for(const e of [-1n,1n]){
  comparisons++; let k=null, valid=true;
  for (const [a,b] of tables){
   const u=a[i]-e*a[j], v=b[i]-e*b[j];
   if(u===0n){ if(v!==0n){valid=false;break;} continue; }
   if(v%u!==0n){valid=false;break;}
   const q=-v/u;
   if(q<=0n||q%4n!==BigInt(r)||(k!==null&&q!==k)){valid=false;break;}
   k=q;
  }
  if(valid){ok(k!==null);roots.add(Number(k));}
 }
 return {roots:[...roots].sort((a,b)=>a-b),comparisons};
}
for(const pts of [points,two]){
 let count=0;
 [0,1,2,3].forEach(r=>{
  const t=scan(r,pts);count+=t.comparisons;
  ok(JSON.stringify(t.roots)===JSON.stringify([[4,8],[],[2,6,10],[]][r]));
  console.log(pts.length+" evaluations; residue "+r+": "+JSON.stringify(t.roots));
 });
 ok(count===978444);console.log(count+" signed comparisons.");
}
// 45 unisolvent points identify all quadratic identities. Two arbitrary
// points alone give only NECESSARY conditions for an identity, which suffice
// to rule out all identities at the admissible dimensions.
