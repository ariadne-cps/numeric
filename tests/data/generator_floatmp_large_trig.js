// Standalone exact-integer fixture generator; run with Node.js.
// This is an offline oracle, never part of the production numerical kernel.
function generateLargeTrigOracle() {
    // All endpoints are signed integers in units of 2^-W. No floating
    // point arithmetic, external numerical library, or Ariadne code.
    const W=2048n,Q=1n<<W;
    const floor=(a,b)=>{if(b<0n){a=-a;b=-b;}if(b===0n)throw Error("zero divisor");let q=a/b;return a<0n&&a%b!==0n?q-1n:q;};
    const ceil=(a,b)=>-floor(-a,b);
    const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
    const abs=a=>a<0n?-a:a;
    const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
    const neg=a=>[-a[1],-a[0]];
    const sub=(a,b)=>add(a,neg(b));
    const scale=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k];
    const mul=(a,b)=>{const p=a.flatMap(x=>b.map(y=>x*y));return [floor(min(p),Q),ceil(max(p),Q)];};
    const divInt=(a,k)=>[floor(a[0],k),ceil(a[1],k)];
    const div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw Error("pole");return [min(a.flatMap(x=>b.map(y=>floor(x*Q,y)))),max(a.flatMap(x=>b.map(y=>ceil(x*Q,y))))];};
    // Alternating arctan(1/q) with an interval for each exact term
    // and a symmetric first-omitted-term bound.
    const atanInv=q=>{
        let sum=[0n,0n],power=q;
        for(let k=0n;;k++){
            const den=(2n*k+1n)*power;
            const hi=ceil(Q,den);
            if(hi<=1n)return add(sum,[-hi,hi]);
            const t=[floor(Q,den),hi];
            sum=add(sum,k%2n===0n?t:neg(t));
            power*=q*q;
        }
    };
    const pi=sub(scale(atanInv(5n),16n),scale(atanInv(239n),4n));
    const halfPi=divInt(pi,2n);
    const series=(r,cosine)=>{
        let t=cosine?[Q,Q]:r,sum=[0n,0n],r2=mul(r,r);
        for(let k=0n;k<1024n;k++){
            sum=add(sum,k%2n===0n?t:neg(t));
            const j=cosine?2n*k+1n:2n*k+2n;
            t=divInt(mul(t,r2),j*(j+1n));
            const tail=max(t.map(abs));
            if(tail<=2n)return add(sum,[-tail,tail]);
        }
        throw Error("Taylor did not converge");
    };
    const enclose=x=>{
        // Choose a quadrant with integer arithmetic, then certify
        // the ENTIRE reduced argument lies in [-1,1]. No repeated
        // double-angle reconstruction is used by this oracle.
        const mid=(halfPi[0]+halfPi[1])/2n;
        const k=floor(2n*x*Q+mid,2n*mid);
        const r=sub([x*Q,x*Q],scale(halfPi,k));
        if(r[0]<-Q||r[1]>Q)throw Error("reduction failure");
        const s=series(r,false),c=series(r,true);
        const quad=Number((k%4n+4n)%4n);
        const [sn,cs]=[[s,c],[c,neg(s)],[neg(s),neg(c)],[neg(c),s]][quad];
        return {S:sn,C:cs,T:div(sn,cs)};
    };
    const round=(n,p,mode)=>{
        if(n===0n)return [0n,1n];
        const a=abs(n),bits=BigInt(a.toString(2).length),shift=bits-BigInt(p);
        if(shift<0n)throw Error("insufficient oracle precision");
        const den=1n<<shift;
        let m=a/den,rem=a%den;
        const increment=mode==="N"?(2n*rem>den||(2n*rem===den&&m%2n===1n)):rem!==0n&&((mode==="U"&&n>0n)||(mode==="D"&&n<0n));
        if(increment)m++;
        if(n<0n)m=-m;
        const exponent=shift-W;
        return exponent>=0n?[m<<exponent,1n]:[m,1n<<(-exponent)];
    };
    const rows=["# Certified independent large-argument trigonometric oracle.",
        "# bits op mode exact_integer_input expected_numerator expected_denominator",
        "# W=2048 signed outward integer grid, Machin pi, certified quadrant reduction,",
        "# alternating sine/cosine Taylor tails, interval division for tan;",
        "# both endpoints must round to the same exact dyadic in all four modes.",
        "# Regenerate: node generator_floatmp_large_trig.js > floatmp_large_trig.tsv"];
    for(const magnitude of [1n<<10n,1n<<20n,1n<<128n,2n,355n]){
        for(const sign of [-1n,1n]){
            const x=sign*magnitude,v=enclose(x);
            for(const p of [53,128,256,1024]){
                for(const op of ["S","C","T"]){
                    for(const mode of ["N","D","U","Z"]){
                        const a=round(v[op][0],p,mode),b=round(v[op][1],p,mode);
                        if(a[0]*b[1]!==b[0]*a[1])throw Error("ambiguous "+[x,p,op,mode].join(":"));
                        rows.push([p,op,mode,x,...a].join("\t"));
                    }
                }
            }
        }
    }
    if(rows.length!==486)throw Error("oracle row count");
    return rows.join("\n")+"\n";
}
process.stdout.write(generateLargeTrigOracle());
