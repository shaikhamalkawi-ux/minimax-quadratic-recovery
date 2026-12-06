/* Neclos demonstration: EP7, Eqs. (6), (9)-(14), (18), (22), Prop. 3.
 * Finite-decimal inputs; numerical radii/witnesses, exact class feasibility via BigInt.
 * New browser implementation; compare with preserved Python research code in tests.
 */
(function(root){
'use strict';
const S=1000000n, abs=x=>x<0n?-x:x, mx=(a,b)=>a>b?a:b, mn=(a,b)=>a<b?a:b;
const clamp=(x,l,h)=>Math.min(h,Math.max(l,x));
function decimal(value,name='Input',limit=1000000){
  const s=String(value).trim();
  if(!/^-?\d{1,13}(?:\.\d{1,6})?$/.test(s)) throw new Error(name+': enter a decimal with up to six places (no exponent).');
  const neg=s[0]==='-', parts=(neg?s.slice(1):s).split('.');
  const n=(BigInt(parts[0])*S+BigInt((parts[1]||'').padEnd(6,'0')))*(neg?-1n:1n);
  if(abs(n)>BigInt(limit)*S)throw new Error(name+': outside supported range.');
  return n;
}
const sg=x=>x>0n?1n:x<0n?-1n:0n;
function sign1(c,k,n){if(k===0n||n===0n)return sg(c);if(c===0n)return sg(k);if(sg(c)===sg(k))return sg(c);return sg(c)*sg(c*c-k*k*n);}
function sign2(c,k,n,l,m){const a=sign1(c,k,n),b=m===0n?0n:sg(l);if(a===0n)return b;if(b===0n||a===b)return a;return a*sign1(c*c+k*k*n-l*l*m,2n*c*k,n);}
const shift=(x,c)=>[x[0]+c,x[1],x[2]], neg=x=>[-x[0],-x[1],x[2]], cmp=(x,y)=>sign2(x[0]-y[0],x[1],x[2],-y[1],y[2]);
const larger=(x,y)=>cmp(x,y)>=0n?x:y, smaller=(x,y)=>cmp(x,y)<=0n?x:y;
function bounds(l,h,p){return p===1?[[0n,1n,l],[0n,1n,h]]:[[0n,-1n,h],[0n,-1n,l]];}
function distance(c,l,h){const z=[c,0n,0n];return cmp(z,l)<0n?shift(l,-c):cmp(z,h)>0n?shift(neg(h),c):[0n,0n,0n];}
function feasible(a,b,g,lo,hi){
 if(lo.some((v,i)=>v<0n||v>hi[i]))return false;
 const s=a+b,d=a-b;
 for(const p of [-1,1])for(const q of [-1,1])for(const t of [-1,1]){
  const [l1,h1]=bounds(lo[0],hi[0],p),[l2,h2]=bounds(lo[1],hi[1],q),[l3,h3]=bounds(lo[2],hi[2],t);
  const u0=shift(neg(h1),s),u1=shift(neg(l1),s),v0=larger(shift(l2,-d),shift(neg(h3),d)),v1=smaller(shift(h2,-d),shift(neg(l3),d));
  if(cmp(u0,u1)>0n||cmp(v0,v1)>0n)continue;
  const du=distance(g,u0,u1),dv=distance(0n,v0,v1);
  if(sign2(du[0]+dv[0]-g,du[1],du[2],dv[1],dv[2])<=0n)return true;
 }return false;
}
function exact(a,b,g,eps){
 const e=abs(a+b-g),d=abs(a-b),A=g+e,B=g+d,U=[A*A,B*B,B*B],M=mx(U[0],U[1]);
 const cap=16n*eps*S;
 const free=2n*cap>=M;
 const mixed=free&&2n*(g+e)*cap>=g*(g+2n*e)*(g+2n*d);
 const single=free&&feasible(a,b,g,U.map(x=>mx(0n,x-cap)),[cap,cap,cap]);
 const mixedEqual=g*(g+2n*e)*(g+2n*d)<=(g+e)*M;
 const J=mx(0n,2n*B*B-A*A),t=A-d,C=2n*t*t+A*A-J;
 const singleEqual=e>d&&(2n*d*d>=J||(t>=0n&&2n*t*t>=A*A&&C>=0n&&C*C>=8n*A*A*t*t));
 return {free,mixed,single,mixedEqual,singleEqual};
}
function q(a,b,x,y){return [(a+b-x-y)**2,(a-b+x-y)**2,(a-b-x+y)**2];}
function capOf(z,U){return Math.max(...z.map((v,i)=>Math.max(v,U[i]-v)));}
// Numeric projection in normalized coordinates for the common nominal box, eta=0.
// A candidate may be reported only if its residual is within floating-point tolerance;
// existence itself is classified by exact(), not the numerical search.
function project(a,b,r,pX,pY){
 const s=a+b,delta=a-b,A=1+Math.abs(s-1),B=1+Math.abs(delta),U=[A*A,B*B,B*B];
 const lo=U.map(v=>Math.sqrt(Math.max(0,v-r))),hi=Math.sqrt(r),u0=pX+pY,v0=pX-pY;
 const band=(l,h,p)=>p===1?[l,h]:[-h,-l];
 let best=null, count=0; const tol=2e-11*Math.max(1,r);
 function consider(u,v){count++; const x=(u+v)/2,y=(u-v)/2;if(x< -tol||x>1+tol||y< -tol||y>1+tol)return;
  const xx=clamp(x,0,1),yy=clamp(y,0,1),z=q(a,b,xx,yy),cap=capOf(z,U);
  if(cap>r+tol)return; const dist=(xx-pX)**2+(yy-pY)**2;
  if(!best||dist<best.distance)best={x:xx,y:yy,cap,distance:dist,center:z};
 }
 for(const p of [-1,1])for(const h of [-1,1])for(const t of [-1,1]){
  const [l1,h1]=band(lo[0],hi,p),[l2,h2]=band(lo[1],hi,h),[l3,h3]=band(lo[2],hi,t);
  let ul=s-h1,uh=s-l1,vl=Math.max(l2-delta,delta-h3),vh=Math.min(h2-delta,delta-l3);
  if(ul>uh||vl>vh+tol)continue;if(vl>vh){const mid=(vl+vh)/2;vl=vh=mid;}
  consider(clamp(u0,ul,uh),clamp(v0,vl,vh));
  for(const [k,c] of [[1,0],[1,2],[-1,0],[-1,2]]){
    const vLow=Math.max(vl,k===1?ul-c:c-uh,-1),vHigh=Math.min(vh,k===1?uh-c:c-ul,1);
    if(vLow>vHigh+tol)continue;
    // Restrict to actual diamond edge segment, not merely its infinite line.
    let l=vLow,h2=vHigh;
    // u=v+c implies y=c/2, x=v+c/2; u=-v+c implies x=c/2, y=c/2-v.
    if(k===1){l=Math.max(l,-c/2);h2=Math.min(h2,1-c/2);}else{l=Math.max(l,c/2-1);h2=Math.min(h2,c/2);}
    if(l>h2+tol)continue;if(l>h2){const mid=(l+h2)/2;l=h2=mid;}
    const v=clamp((v0+k*(u0-c))/2,l,h2);consider(k*v+c,v);
  }
 }
 return {best,count};
}
function solve(input){
 const low=decimal(input.low,'Lower bound'),high=decimal(input.high,'Upper bound'),aa=decimal(input.a,'Reading A'),bb=decimal(input.b,'Reading B'),eps=decimal(input.eps,'Tolerance',1000000000000),px=decimal(input.px,'Preferred x'),py=decimal(input.py,'Preferred y');
 if(high<=low)throw new Error('Upper bound must be larger than lower bound.');
 if(aa<low||aa>high||bb<low||bb>high)throw new Error('Both observations must lie within the declared interval.');
 if(eps<0n)throw new Error('Tolerance must be nonnegative.');
 const g=high-low,aI=aa-low,bI=bb-low,E=exact(aI,bI,g,eps),G=Number(g)/Number(S),L=Number(low)/Number(S);
 const a=Number(aI)/Number(g),b=Number(bI)/Number(g),s=a+b,d=Math.abs(a-b),e=Math.abs(s-1),A=1+e,B=1+d,aa2=A*A,bb2=B*B,M=Math.max(aa2,bb2),rf=M/2;
 const rs=Math.max(rf,1+2*d),K=A-d,D=Math.abs(aa2-bb2),rx=K<=0||K*K<D?M-K*K:aa2-((K*K+aa2-bb2)/(2*K))**2;
 const ro=Math.max(rf,4*d,(d+Math.sqrt(Math.max(0,bb2/2-d*d)))**2,rx),rc=Math.min(rs,ro),rm=Math.max(rf,(1+2*e)*(1+2*d)/(2+2*e));
 const scale=G*G/16,U=[aa2,bb2,bb2],zScale=z=>z.map(v=>v*scale),T=x=>L+G*x;
 const l1=Math.sqrt(Math.max(0,aa2-rc)),l2=Math.sqrt(Math.max(0,bb2-rc)),u=1-(s>=1?1:-1)*Math.max(0,l1-e),v=rs<=ro?0:d+l2;
 const x=clamp((u+v)/2,0,1),y=clamp((u-v)/2,0,1);
 const m=clamp(1+2*d-rm,0,1),p=Math.max(m*e*e,aa2-rm),mq=d*d+m;
 const hh=m<1?Math.sqrt(Math.max(0,(p-m*e*e)/(1-m))):0,t=clamp((s+(s<=1?hh:-hh))/2,0,1);
 const mean=s/2,meanZ=q(a,b,mean,mean);
 const threshold=Number(eps)/Number(S);
 const proj=E.single?project(a,b,threshold/scale,Number(px-low)/Number(g),Number(py-low)/Number(g)):null;
 const preferredIn=px>=low&&px<=high&&py>=low&&py<=high;
 let preferredExact=false;if(preferredIn){const xx=px-low,yy=py-low,vals=[(aI+bI-xx-yy)**2n,(aI-bI+xx-yy)**2n,(aI-bI-xx+yy)**2n],Ae=g+abs(aI+bI-g),Be=g+abs(aI-bI),maxima=[Ae*Ae,Be*Be,Be*Be],cap=16n*eps*S;preferredExact=vals.every((val,i)=>mx(val,maxima[i]-val)<=cap);}
 const solution=preferredExact?{x:Number(px)/Number(S),y:Number(py)/Number(S),cap:capOf(q(a,b,Number(px-low)/Number(g),Number(py-low)/Number(g)),U)*scale,distance:0}:proj&&proj.best?{x:T(proj.best.x),y:T(proj.best.y),cap:proj.best.cap*scale,distance:proj.best.distance*G*G}:null;
 return {threshold,G,low:L,high:Number(high)/Number(S),a:Number(aa)/Number(S),b:Number(bb)/Number(S),exact:E,
  radii:[rf,rm,rc].map(z=>z*scale),centers:[zScale(U.map(v=>v/2)),zScale([p,mq,mq]),zScale(q(a,b,x,y))],
  consistent:[T(x),T(y)],support:[{weight:m/2,x:L,y:L+G},{weight:m/2,x:L+G,y:L},{weight:1-m,x:T(t),y:T(t)}],
  mean:{completion:[T(mean),T(mean)],radius:capOf(meanZ,U)*scale,center:zScale(meanZ)},projection:solution,projectCandidates:proj?proj.count:0,preferredExact};
}
const api={solve,exact,feasible,project,decimal,sign1,sign2};
if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.Neclos=api;
})(typeof globalThis!=='undefined'?globalThis:this);
