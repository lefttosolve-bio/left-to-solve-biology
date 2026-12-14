"""Independent verifier: centroid generation and exact unique tree count."""
import base64
from functools import lru_cache
from itertools import combinations_with_replacement, product, groupby
import sys
import json
import zlib
@lru_cache(None)
def planted(s):
    if s == 1:
        return ((),)
    out = [(t,) for t in planted(s-1)]
    for left in range(1,(s-1)//2+1):
        right = s-1-left
        out.extend(combinations_with_replacement(planted(left),2) if left==right
                   else product(planted(left),planted(right)))
    return tuple(out)
def sizes(k,s,cap,lo=1):
    if k == 0:
        if s == 0:
            yield ()
        return
    for u in range(lo,min(cap,s//k)+1):
        for tail in sizes(k-1,s-u,cap,u):
            yield (u,)+tail
def topologies(s):
    for k in range(1,4):
        for v in sizes(k,s-1,(s-1)//2):
            families=[combinations_with_replacement(planted(i),len(tuple(g))) for i,g in groupby(v)]
            for branches in product(*families):
                yield (sum(branches,()),)
    if s%2 == 0:
        yield from combinations_with_replacement(planted(s//2),2)
def graph(T):
    links=[]
    edges=[]
    def join(x,y):
        i=len(edges)
        edges.append((x,y))
        links[x].append((i,y))
        links[y].append((i,x))
    def add(t):
        u=len(links)
        links.append([])
        for branch in t:
            join(u,add(branch))
        return u
    u=add(T[0])
    if len(T)==2:
        join(u,add(T[1]))
    return links,edges
def characters(n,T,c):
    links,edges=graph(T)
    assert len(links)==n-2 and len(edges)==n-3==len(c)
    leaves=[]
    u=1
    for row in links:
        q=3-len(row)
        v=u<<q
        leaves.append(v-u)
        u=v
    assert u==1<<n
    result=[]
    k=(n+1)//5
    assert all(0<=a<k for a in c) and max(c.count(a) for a in range(k))<=5
    for a in range(k):
        groups=[]
        gone=set()
        for u in range(len(links)):
            if u in gone: continue
            q=[u]
            gone.add(u)
            block=0
            while q:
                v=q.pop()
                block |= leaves[v]
                for e,w in links[v]:
                    if c[e]!=a and w not in gone:
                        gone.add(w);q.append(w)
            if block: groups.append(block)
        assert sum(groups)==(1<<n)-1 and 1<=len(groups)<=6
        result.append(tuple(groups))
    return result
def unique(n,C):
    """Count completions capped at 2; every split must cut at most one state."""
    o=1<<(n-1); total=o-1
    # Enumerate all possible oriented clusters via the smallest candidate
    # universe (the first character alone).  Then intersect the others.
    def size(blocks):
        return 2**(len(blocks)-1)*(2+sum((1<<b.bit_count())-2 for b in blocks))
    first,*rest=sorted(C,key=size)
    A=set()
    def add(s):
        if not s or s in A: return
        for groups in rest:
            hit=False
            for b in groups:
                just=s&b
                if just and just!=b:
                    if hit:return
                    hit=True
        A.add(s)
    for x in range(1<<len(first)):
        s=0;mix=[]
        for i,b in enumerate(first):
            if x>>i&1:s|=b
            else:mix.append(b)
        if s&o:continue
        add(s)
        for b in mix:
            z=b&total
            v=z
            while v:
                if v!=b:add(s|v)
                v=(v-1)&z
    assert total in A
    choices=[[] for _ in range(n-1)]
    for u in A:
        low=(u&-u).bit_length()-1
        choices[low].append(u)
    @lru_cache(None)
    def count(w):
        if w&(w-1)==0:return 1
        out=0
        for u in choices[(w&-w).bit_length()-1]:
            if u!=w and u&w==u and (w^u) in A:
                out+=count(u)*count(w^u)
                if out>=2:return 2
        return out
    return count(total)==1
MOD=0xffffffff
def color_at(n,edges,shape,trial):
    s=((n<<24)^((0x85ebca6b*(shape+1))&MOD)^((0x9e3779b9*(trial+1))&MOD))|1
    order=list(range(len(edges)))
    for i in range(len(edges)-1,0,-1):
        s ^= (s<<13)&MOD
        s ^= s>>17
        s ^= (s<<5)&MOD
        j=s%(i+1); order[i],order[j]=order[j],order[i]
    used=[0]*(n-2)
    sizes=[0]*((n+1)//5)
    c=[None]*len(edges)
    for i in order:
        u,v=edges[i]
        common=used[u]|used[v]
        choices=[a for a,x in enumerate(sizes) if x<5 and not common&(1<<a)]
        assert choices
        a=min(choices,key=sizes.__getitem__)
        used[u]|=1<<a;used[v]|=1<<a
        sizes[a]+=1;c[i]=a
    return tuple(c)
def unpack(data):
    k=0; pos=0
    for x in data:
        k |= (x&127)<<pos;pos+=7
        if x<128:
            yield k
            k=0;pos=0
    assert not pos
DATA={
    19: (
        'c-pm?+j7Go3`99{{{NfXP8`PwUGbF3LmWU}q}57fjA$_GgZg4F(=>M6zB5G4U;<*<`58xWMxMH21=il}8N@UNyY}|Cfn!1x'
        ';BZYBSizly^RzudH8NX69LB6Co{ugoJTcu$1shd5@rW~BkL2s*;ma|I{V%yghf9svDVZUm|80(4NBQSMDO5QRk63sy>wxJh'
        'T;JiJ`!(SvMnU2k0<48Z6hDA-&dc@V@8c^~r4zy-hT~_<SmZ(%A-u!N--kkG(w-(&gp#~B<Pdd8oQ@<*PYi7fvKvF&<hxwd'
        ';w*DTOI@o9q8Z577r+b$s)or+_hIKCb-|5W7}Ir<_ZFC14GprfQ%w3Pu@WWG7L(UZ24)Q?={<Xma9$AXmWPTLmRw@kB}0Sf'
        'MNnja_4{~3Y$f|Z#?z4&|J40h<pXgNkGs5Nq{c-1i2>(z&4>l7DnzxKivb~(ZyH-E2Xf&>lmy<W_<k)*Eb!|R?QD?SI~t*m'
        '3)ZFO{-zo~-A+#80~fk)BJ8;b&d1{$qv%SVfhu?MW)B*+(-Y8I15UXsjcm!uZ&~G()+M`guQ3v!bZ?<VY2si$gD<kXvv`>j'
        '^FD(5XN$0N(GL3oPfh{|'
    ),
    20: (
        'c-pO+Sz_BT3`F_B^!`_FYgyugm5%+BL>5Wx7!1=|^r1Cb{#riWUesIq!P-tgnBRr%CF0%l*XFPIXoGMgCN<wr<@zaV@lXnT'
        'f38KB8RWLJD_UR0@#IsF4KpCFy6ETJ`Yc+BEsJgS<)J8nF|D(IWIe|Z8gakruA?y?;J+G$HS#vHgu!K~IP#(QK08XslC&*m'
        '1Z{)KV$yffX<4o+3wLGV)@li#B^yhYP|L}Wj;g2q7hXk$Gb*>z{X%1NP}+K!ntndvieMc^&rFj0ZnYOt0`iLTD|-4RD$fhD'
        'lrY(J7G>VMxc|uoOo~V`G7Q%Z=~d^j>tB2>`X@{9u^+?OzK?^zX=GL|t1fB#mb&;)3+Q>XCr1NL;XSWlgpWiS#)eFkGOMqS'
        'yDWJx7fH%y>OJ!6#%{5$%7z64lR}4^N=jkBOkG8ave(%<i6ghM9Y!OSM^f$tmRT^zIO3E8!9&;FUVni`qlQ1f|JcU&J?eB8'
        'e%A$wPm^GepjVnLa<PVN%c5Gk3&P8K7{bQ@s%98G%b;?G^NJ)oWU*|oQ7&dA8sf~>eB#`(uK_Q}P4huVC5KG}@9p-N&3<A-'
        '5yO9C%!^;gp7jlJOoBhGp@NWXXo9G&kZU~`MFQK1*DfMN)(s4D5Lse%FPep7uu~Fq0;UlRl7wU08G|wXF7}sv9)lAlAbv+D'
        '9y2J2K05qtdVFP6hyebO;}25g$%=|X!%cmlwdp|0MF2chl{09MtuTTM7YBQQin;Xf`A16smBx2`E+~AosHlU7R>Ku`0Kl?{'
        '8}%7`_C@-wV2~kgY%BG_8`ku|0tB+w0g*_M$EJhwMD=pjDyYmHM#J7Wl9EboUBV<@kiDDVupEz1rq1COlY-NvpwE7fZjZs#'
        'h%3`XZD)?a=xXRH|C_RY4rG2sym4@1nFXW>wfKtcrv}EYc$9|auV})z9B8?yDrXP+-Jztk5c%Q(M-A8F+{=eoN;ra(QN~&`'
        'Ul1)fJi$doxbdoj7&*zIcTntW&QB3qAmGvP+2`7T-ZVPG4NU4F-aEJ(K%$W%e*)mzKX8%*aDD!S8h>+M4im7wG7>IWAff|4'
        'lV@%I6vh@GPe*8QnLK|c+$X0Mn-B8;u-wW49?f&wrU7ykKnoiVr2sR@S-WV@NK;z9OwnShfKzvhZB?6!9}4vQzYoYq=y8!&'
        'tA1M=Mlaa}(#F$>z7IMGbgAb96ehvgIdXs&$i&4Wu9o`;n=yT%g8v>CKjkQOT>@B6Ej_7`EzM^W#{A6(KKi#xuo$r5aCU}+'
        'v(U$*+G;({A?7R&tPsw)WU0%=n(>$tp4wjzw0|!Wnt8`iNg0waal2S>jo7!AzFw&%m{D>=P6Hh#&u(czUNoG46ez4r`V8Tb'
        'g9U@PLULQNM>o22j$OQmlkB`^7=<$N%CzLQ)lEJz1b)YWDCbI&p<0_&a@jnTU9=Yn?k7yyVhWr@okCn3^!2!gtry4?09Ko?'
        'jz;(d@8CWm`d^uOlDGBv3ph*#p#'
    ),
    21: (
        'c-ozui?-Xm3WW8cod5kF`RpXVa2aH!U8`Mfx?{@-hG9S+WB(VHKj8hR|CHl*`Rdm7<-gBASziXfq_o0^MNt2npH|ASy@$gY'
        'Y4dh}|25O29}i{Cck!Ph@4?oV@bHm6exLlHzx&0@-HV6sZ2S*l-G?36xC&phgEptO6&nj<{ID7LOWRO8&1aE_g;ihRCo{UO'
        '#C~z4ugy(-_V;UE7hwejwhqANIdBL-6XNmn*|@egX$pvlB!;@#=|x<zJo5vx2p&?9Z&_csqp8PeoEkJfdQhg_l=u)9{!aC*'
        'Ki4wxe0Kibsxw<!9IKdIebhcg-3wF5@`h?!U`d`5c9NRA!mSS6a*lI7Y6zeC52(&MZ6?oTC+;)}uy_ILEu{%~NZhB%iFR3L'
        'K(}S1gT?9@)?AJrl^8v;vGO@q5iD<n^qTsxR#(KZ{0}zS!enM|ZkBZX7)YD3VFFxmO@|yNP`ZmG_e2&PX8sg4$Q28FZIKdZ'
        'Hgl}UrTNCwNYSg-G&AF5me96i&uLNeyavq%McRqReAZ^Qaz7pY=tnhcZZjoeMQ)vE*T$03NH3UmfrshLI}VxA^G}4l_wp4*'
        ';-O00CKVFtY;jv3gKl?MNjUgYWkhMCT90ZVx~1PIGpqL`$Kh=8I+L3=3oR-tN=QU_NdZYj23o_F>=PLAo3P_{$7*PMY~my+'
        'GRDc}uf)<2!}o>ky7=tAly3#&AtRs9gLFM=oF6RH(Q>we)Et=mJhl8Hxs(VOoDPi(;UQS+xs;<35;(WI19D5){A&af0;KQ-'
        'E7`i)(&zxQaxun}3h|40u=oz^Z#8S6QgPU+;)-$UH3JwPsbt<x(P_ULtK6+cah@+lxt1$Nu^z~79dK%Kr2X`^tv$(u-L7=F'
        'Q$YrW!0x%&xa+xA+AK1WFuB?YlX9-<O}okli?Pe5&maRCMW=HD!P|?LhlgZM!yN(rcob=hEzSBe8I2GKd(hKnrb`y78hnNu'
        'mdH@hGJ|re7#apEA=z4XtrlyEy`H<`k^_&>!BXZpMU;zKI7&g)g#*Jexq%1-p^<DK_S>G8z7|7NobL$ROK_npxu)1sU*3QJ'
        'J}tRLyq+%wct+dJiiWXDxRjDw5^Xy8x1^t-dkKhknMOJ#Q$;Em_S{^#ZdHL!zU+xrsu{Qf0->3b1V&*cDGE;k7{rh=g~7*{'
        '-QL`^f6z)FoU-9<>sQ$rOZ)P@{A_FaT49E~js#9(J5+a;XjGj9%LF|a4cSIoA`8YwW_ggAR!vDJzy_he^T|SqRi0)z?rc(_'
        'uc^V|vBf~1Dsn;RU=|71S^<yoU#BfwqIirpw|84$RXg|=Say4JxsVwlmAmMhN&Wa<`hUljr$v`J%C(Q%n-`>>I?;pzE%alg'
        'RhMNkedlV~sLV@wRH`gy#3Wog0<cr%&?(VEWV9?r^jGzZvdfpFE>@o7vyb-PM(>FPn)@NN-}=Wy=$gr0w<E0_;|4cm%%Zp$'
        '%Zi%H7mykjC4;b({$Z(PTp2-hUTubacUeL>)OCT^Eq!&pmow<fBOevf)I~MLQ3*J0cVf<Yp4@&}R6wH^mRWhe$b_VR0p6_P'
        '*cK-aLi+0`KrDogyG9c+pMC8)ZW4*CzsOUpKU86>+Lq191Sy7I9uD*h#g773q?L9d4Vz_wR-?qg(*Zg+1-e*_-4Q0_r<JIN'
        'R+q8@_Is7HY$zAD{fdFa!>%^^r`+$h@6j;iaba^`68d=vRp)zEmo3A<qPkYpkrM&U_aE3zvIyA_%}9D*e`u(=o6WYkL`rr<'
        '*VBz`w3t-Qxfm5$Hs0|qD&YjzRqaVr4hk{S8;KkHEy~OeA4V`#*H34x+CR87VqP{IyarW}QGhR41Jag!9ny?cl+ei1)(J4Q'
        'vckM!?m|PVI&>#l6GbjvPf}K(ehLU4l;Y(b?tS~#liV`F`=8SuM;mxhtM9VD@WNbiTEb;pV(m@A{yS)qjczXZ!#Ie8BdpR;'
        '>5|-(?k?=?h>Dd^$BGAOQ5?TS7JjiIf-a;;oY>IHYzULH;zJJ*=CIW?f0F&Y*m;ccV68SMA032Z_yJ6KE%}t1vyfqhto|q('
        'GbLHr@XcTwYQO?;-T4uk)hp$6j&6i_q}U1gT6;E@qsPc?Y5e>dQI97=BT=>d%L3;QyyH5vCQi@AnjAWPoS9JVLiLy|G39n%'
        '6gmI`$~%3_NzW&iB)e14tp+jAI_a_0+5MG~(28!bZg(83^_>(OPl>m$7flzHj~xS2(QV<@lMVGwGd%LP`Es8b_8*y#(X3yM'
        'R|s*slH-HwD0)fp`j$e)m=T=`O6nxcxiwwvIQSgOmC}SWF{Q+!e^V_wCxQlD=nadC)O6FM#Tc2oV*i+_I{;*jZ6q_s%ENr_'
        '<6Wc9H9@_R)3P(#ZTl%02*vMJ#UqFGp2zLum|BS;+4CkOfd&VB6NTtlN+m8tbmaE^>tWcYuOy+;xH83`-HUsZ?UoZoP;rjL'
        '5IBhrJv+*tc2e&!tqG7R-P>8h?qI*6lYf=TrDbA~(1EI_=?1Oue1M*8oSs348q_*@I$=a;abCw#j>5qSUbZ0jG)a_Vr>X|I'
        'VR;O>%&U8Q4_y##U(OyywVj`|u^qNRt6l7$0xju%w&xw`WQ91sNIUk`*!-yyk{MAKyrGse1#$O=ah9e@cp80AY$csu2lZUA'
        'StH6n4I)R<PiApuLkzw%l(>Y4x$X#vK~^*J<X>V3S0<a+1V)65oH*`6#g-!OrUaj>G?N^CdViSb&l`+-p87&A<3T1Dsgf^j'
        'usnZpSC2a<a9UBek-WD~IX~+acYO#gH>b)DB-zOc1a=BeCJv~S#_>!Y<8lx$qN>(8LaC6|gU{%)J(e>w+;Em%i$`>kQ&Eg%'
        '_LB<emmDIetE}*+#MO?KTjXx8$85C#B9eY9dv2~95<8A{QCH>qeu|ms^t=p-KjU{u#b=s?DaePIMz{)#lC#;FLl^kw6_PJ#'
        'P!B_#o)JCM?o*>_R>m3hMROSV7L+}CWkzE0I0!)7QL0D38LB>NCU>hRHiI2VHSkH5R0w6of(Tw(h5_}7Ibv;w=4m&TEa%i8'
        'g(AkFH%J}$BWg&2#_kQM=02Ti=O-&2Y__*e>SI}>d^oAQs2mw+O{DrDqW6jI#Pu3(k!sNB<_4((1j|OElTe@nuDm_0rT)SJ'
        'P!^$$w%$zSNP68#-{gA&%8=emsA*dVf>_j@D~V$FVx{&NvFvP*KFwNsD+HhSSP4O#p1wVNk1F-Bd?jwHdcbTwdJ^jJ>FZWh'
        'M^uvSYr&;Q$4lTnuIL}<6j$a&eyC`i56@$XDE5;@8P-wT2Jb3aBVy;0DO-juS_RMl`KAcivh>I8^Jashc~?*rgVt7K6+z*h'
        '7qy1GWpGFwX3R|1>X_P%Gj;Ad)~L;S*QFp#QHK<WNpo(z2FIM6vv?7dn65%8DvWXprgiJ^t`N$bBtj0Wqud_&2zzD5swRad'
        'JXfz2ODX6aF*iqC{JWHT-K9~M;khujuAzS-mkoIz)kU0DthG>bX3%+2L}(f~26@XkK@q&7bhoVGT&CL%)&v}MrH3^#%{}wx'
        'MKDb6t3Ab7?fcj&thf_i?P3&J2n7Q8w+uW{mUhzXa~jK9kamh(>XrOi&3++%O&LI6co9;=^28h~_Dt8b3!1W(-ie&^56uWu'
        'jZdszT({hqYVqOV&FUmB?Klle?Q(PQ?u^0KoBODfGGVU5;-H2nLFSDz_Fdz-L->ogMO)ag?e{F^Id`g5albeMJqb=C1+)a0'
        'JYM+I%O?XuSbCL8lZ=Kw+Rr^sfvsLRSEwV&CXJq}g_IrX$b6UUi6^h9I4bnov&(!EV+gf5@*JT#7VjPIw%>HKolflvCuho>'
        'Kf26|FeKP~R``>M_Ez|(f5g&%p;Y<{EdTdkh)D^mBB)4H+mkszef^M=wqA0v_@Ue-P)cCr-ra#STS<^8Y$#JiCA6>p+(+p)'
        'c{W9`IrczjE#8pz5Ip@;^P<bd#PD-Ea_c|tFUAi^`;cDWXMxs!ER`t=-IJ>UQ${yra#;T5s!bLuAmYjjP49zi7nPNh@!=f`'
        'hd4^T9T(xaJo=^QaV<zC=w+wxy#%oo6(-u3o!7h9HeLVy3h!opO^Yu$<;G>2wyA$pfjhWdR>H&E9M}vWyq;>Qu#S_>)<A@t'
        '`<rp|?SUC}6BO$#+)XiRcp!Ip^ibnu5m*r{nv)-@wWdexsf=g_4F8Ty#;Jf$a83RXauO2;'
    ),
    22: (
        'c-n=1iJ~N_jw=#G_MQL#;de3sTQX$5p1HN0$|ZsTFS0DR)*9OPm-pBCH?YNzoBZ+bHS_Nz-XCzi_3!mvUd{L8dPDq3{(C>1'
        '{QiIbb9oi6fBC)xKR)#DUmNqUcrS|axB16){rLVqua58S%KLN`+Vwvi|M2%kbH(0w?f<p!3N#M6ruY}G*LLU%qwNb_e}sM|'
        '*8j~9>aFLx><=K;EkG|7ZQtm6WEil8-M`bWMsGPks9e(ZbAJ5?A})76%C!g9KYTxPy#LI60`@?VzrR0=Ee5}e=lyNWe`UPS'
        'whrgle77=eSB-rb_M?o|o3Hs>c<w#6_6zc5$M)>|d)FRe+{62J=pN2Dcj)S_k1x-s=dM|QZ+p`t&)N5R?>#fuEH}wGpCIZs'
        'r{54dj?EvJI9K{}+YIqOKR;{b&}`Gj53!%fvNG-1*m?+%%k@6GE@z5s0l8N9`^}WSzdn;h%Y(Y?6$a7v(|gv1^*mZ}eBqa2'
        'iz}C(b|>~8srE}x9`%vG7Y#KMW+v(8#5NGtv){|w&1Tc>pj+#34)5iRYAfG&<6;Hy?!SFuaVyNlKt4<Qz2N)!crh;9Z1>m3'
        'e;>{J9brS_#BYxgTddl!G@du-1G%|)V>qoi_;V5C{Hb-?doTX*?j<|ukZX9&VEB=z{nxp_CU)gKM|*$gJ<ls+TnzEcAoKob'
        '<k?e)MVw0meOTXJJEr@a&tdPgZ4j$N!P+=~?-_sgKaS+#K`!UPoiZ~XNe`cA61^24r5Ev8yTgwVb5RgBeQ&C^Jqpt%(oBT}'
        'BkzWsPl{`|Fzxi-NYlFUea-w#J)wD);ZG}WF+V%c3Bp#c)nQLp!F+yy5yX2%9bz}$+eRGeH%=Pn;{ddJR`=GIjlnaFqla7b'
        '@mX-!w&^D&bh7|;Y(EG2zG=Kk-N9jv<!W~bbZm7y5cR9~GBR#|eS5oEJX|8@cejIkm1ck<ujq3>BF$r?J#x(O;gR*4PiOku'
        '<w)3aL5I23<=N(%eb$oEyh`o@*{9oavqV|*yV=}8z)!h_pMz`?fx&%?`YpaOOY69K!=C4X*zprJGf@K=UyxCFJ_D?+013%h'
        'EyY}xY45p@cH9?t%=2V?{T?_mkZaM28n!?$V!ndgNr(&4uypP`#E$RG7j!-K?zQ7W!>E4u*XvW>#U3~;F7nJl?gO%DKr6>W'
        'Y+9dRHrDt4nV+7Pp=%BxPLO%%G`+Bxs_mGWw!gb>Ky1T^ZHeEl+}kC(-M)C;odv*=mCWTNfwZ)Q20<3Z&MN}+8Lv-&LmDzN'
        '#573}9)5Svcl}0hdJeyPKaV(8B+*yG6d^^AT{C=1`bq&X4JAmqcQaaj-F!xixt+0|KHRFWYxpkEGZ*InW|a4tA2)YG|8t*@'
        'Ea6|=fNAN8;%RX;u5qE*=Q!dVxtlnFeO~s6GY>hXoz#GN-xTML`Tjoe#7>9+4)Y-Ld-i(IQySiA?zf13!n*CyXdNNljO0cO'
        '+BQLBdWi4B<@pfzux+zBw;ek^`_(%_B3ERSKh*^0eLS)1jO=m+o#E^-jZ7P3FG-}wa*!j(n(vpqV611@SJ?8t?6X$AGxMTp'
        '*a6sQ=f{1xj7?7u!hAq+IvF9I#7N_Y=Rh$pvzeKdvV;<n?X_kY%PnjjCB<o)l~^Ff@JAApYp5hKOhzkla1c2!N??zbDXDW>'
        'yHpc+>_aa9eb%xOcL=Q6mFygqW{z{yY9Q=+MSEaJYHl<fX&Tj7<+DSegldg{<U%{HTb4Ef5BSlF9Yuf6tO?@}94uB7_U!TQ'
        'ULbvlp1%3(<3VI=|H&0<Fq5Hk-}nH;?{uDkW=0D&n*Tn&<)gZV$-RY{pC10%zA>Y1hJisV*b4ltc$CaLyb4Q9A<!K2S@XO%'
        'TpsnjzHNb#TM}W{TLd8soBZxkW}+1zJ0?^~@%gNYt^rtx_|?*2JH{}3;`cD@ltI?zlGzl<d_RP-kx|*cj3-;SuO<j_cTCeL'
        'hakh^neZ-rW(KURV8DuZ)_O*&H{H+<T>R+#UE#*7S~<_4p1ci??{pK`p-xl$MW0d+ATBW~s%7FC2gTu|A8L*gx*%fsexh;`'
        'lfdwd_Y$5<;G>_hBUW~`MYL*yo|&d)f>!cNJ>LOOaGx~UW-v@=?Zf9iRxAs*J*(W-vto(~?e&=!Jr+9TVaj+MVS(iVbX4f7'
        'uk-*VFe>(ZUMLtgFan-S&`G&`2xO60_EsTSq5K49P|iC7YyBn(iN;3AXLhK0d1ybUZaAl7sV(k`hbICGo|}+UNlsVQ01}iO'
        'YqJ8vOZhI+DJcN#<MP~ID&~=8OLmPxQEHO=wz*@%?}`uIH$A?;IV5u$+Lg^n8E%KJXm;kdDID`JqvAc)j9A4+_eX47i{@5k'
        'Ff)C-)}4;-BM>_j9Bh=#W0$EWytHBdj9++xz{7zzK@#WtC-zKP&QTNJE`^5lmETlJ&rpwq*f+@x{3m$8E~SqQX^NAK;Gn~!'
        'nI53RcQ*i%Kk+ZIGo%^zkeA0t21D~JpOw;ELE-(E-q&LGC~|6X1>q~HwNTW|iM}1br)#{R10{;JP|57$GzXsmAI99y-Qrfv'
        'SVU@4*c(&h0w9lE7Gxo3)j{(-zh_xk;cVuXo5rh)A8QjOS~US$6`Q#{8DSE(Y7E4Jr<>ITWk<L3B(SIHoTxW(uRFkj`Ntjw'
        'spuKCd=LBOg<{@A^1uHi0bRFmwg-uFn}cj=9mEiFBKpgPj_o}McZr>8s4)8d`0pcK4j3{}bQ^WllDZaZa4V@X3xey2QEc;*'
        '4t&f<GAun-N4WmfdsxAbe92Cvzvq1)VmkCMhA<-zuim#0QN0;T+RuO*Af=wsf^U)qo&Zkv>$+utP`bwsXkzyw!pUjVRyMPu'
        '8cojAewo{3&9{%m*hdrXh%B)4p7{cLK;GdG9`K4NMpL?mA1p#Fr{z3(XnX5tdAfd7At&s}{t46&78Rg*&FDul7&RNnb2^`W'
        'Vu`@LECi1X5p@q(Nb_BUzIi;$SSM(AOCih*G^@IRUiE%IuNPQfEfWf^K8rDd%xeuX2|FcQcbuww2x}w=AWAraOg7w56%-Sm'
        'AB4oVcj$6p8eTH?f-swh%I1~Z;qSmo%E`*gHoUl`_zQY89?}r_5kipyED-N{sCr^%N-%O1M9L@Pu)5@;Ufb+7N03_D_(|qU'
        'o(9eY<c;?E^8{$A?ZM6q3`0h@nqaFTc|4H8JGgiL5fyYjpxbu4U^(5Id{eWsyjN1O*?7xnHQz2}ECH^VQ5exsc~W75c(4w3'
        'M!*Qbw|7B-j(Mawkz{MJUTUA=u!OU-4;!M&8a0$G*JIFt6eRaiLyP}O!ZTCFmC-RxEp>x3o*YZ*K4UM7re^()h8Dlq$b%f1'
        '$s)7JsfnDBL%v33QYjv4p&WEj?&D-nXkydQ4_|FSEwYLvJg$VL7A@!iw_?@46t<ov5wxat=?xW*H`iOB2C945C4@UY_Zl9p'
        'C)Sjk0AU_Rb*)fa<N(HR-PjKjjYE-)a0;1ij|N$?CKbz)PW8B)sJMVv+m{TGWe3I(eoUj6iCZZ^D&-EAM2SO%7;L7Av4G7X'
        'Fe4AO`(t7$?>Aew3*+b@@w}&+R_{r!q_9HvBC{s|jT$71O`^CIp21ApDWiu=yRLZOiwK9#a`2XU?1^+xE6CL`4DqypKFRb1'
        'n(U+8mcZ;V`c7fJ!gpoZAs%@aB%O`QvLQsWcPSOV;rBOwlHJkdqlD6k!pzEA9JEaAYdO=Gk;P!t%GEOAl|@Of+OlqbVND+C'
        'o11O)pVirKj7uJ6Jz<CFHYzSN=r%yB5RP9_N2T@758upeUf%N>_X<{7(GV*O*#NvT@oc*v85R&+w4{}i%Kx0n(|f_>|JJMa'
        'S^>Gqrkm<s3&y<FQone1Il8cB+JD;$(9_fr-?po^h<qIyN=cxe;rN7}^M*DFE;%;Ph`kS`&4eL`+fa*d!`y#qC5$JE>XHp~'
        'Hvh&}=>+?_hI)wp)`Vd=Im8TX(k{@hn>BzJI^<9B!w`BZDwsp_3hZfOSsE9dOh+_r`N^shH$`avgoo!+4{v7F80c|ohSY!N'
        '<L$zm><hMz6sZIsg2ar2w@*}ZWblg`t?V3h8a7mjEq>75(hjRK{hfsuiNxkWe7Ecl*G8b!5w)weov|Q$K$?1bxQK*ZS>D*-'
        'L)w*ZpnL`rSDXa5Fhlv6bh_(qi^8tPOKX%JW-V+JXJniRc2rrdz(Q!0HN>02-K+H=X^=vRm0)2)G0|)XBkL^L3U&L+n5`FO'
        '0o{;FK9cYQkLm))foDX$0A<Pnn#X|9`!`0ALEbRJ3Y?w}eIN)Va(Io=JT+>OU<DJ;d}fc-0OT8&%cKAW6-+7cpszXX_Rqr!'
        'Jo_{iwzrV8D;Yi_5qIM7J?gz=`PjOeyK!L{HEE%djNv`uWAPmsB<Y|cZo(f|sI+o8WqmE%w?p=kkd+gVvpL{v%zIlDNetlF'
        'i3^A8fClUKWcs2dW@jL(-?2EyVqU}E*3tf43s3vhDyCx)SZ}|&pU^&5V_Pn89FJ3Km7A5`gRoGrn%KZei$gW9V?%#T9!a;%'
        '+ABrLO6!U&DB^DgDM(K8W#M+7#3{p$hO{9jNQ#VH<TT}>8W31=C<|gym}$nTDK%UII!3FCY?56>gfsnK)8~kOH#^W@=E)97'
        '@Qp@kkJy;O+wCAJji7NH7P8G+Z_EwX4-!X2C&bzRq~M(QroPemSZnd@DshBh?>6t@%{0Vj5aw2wZML!n<8voT{X!#}e8mrp'
        '1oo}Tyw&eTUqLdxsHKi=MwoquNqE^u;d`hbfTdry9i0;u1jb1ew3OEUmGZf|8*e${8Z;eFiXN&v1#EY#dWFVVxBg6Y_cOd)'
        'zs3+KY(3qgxm(Uknzw=U;C`Yqd(wN)0Fj<=Z>aIobPer3CQ9WHv@%s9b2NTkR<n4^(&Hv5+*L(Q9o^t=I##m!DLEjonJ1y<'
        'A0&=2I0+Ip(~^L(87Bn=4cag3i^sm=y<X!-4&9qKmf6lwDQ4$&7oe0A?oFY9w3%v^9m*@;kKpmRY8;p(Z(XHwu_L!HliN-s'
        'xYRhQ)99mCc9w?urfnc?ZD99#Jo3uY<u@}Q51sww;vb2Rpm@Jiq=PT6p(`$V7B1b~vj!2@J(4Dc<Qtc!c_{rL;`~wV7$k>i'
        'r4xZ^La7y|CUuFU_KJ4)NM1B2oPXUI#m_8g-U&!8;CN`X(2P75WX$2=9&1tNhbGB2seqRfiE6NW)XjEJ#9Xbh{ycrf2Z@|o'
        '&NY(cvxs2Iyk@Bw>#r9Ff?ATt@Iv^YFw-RO{V&7s{T4kDB194t7zCNq*^AMa$qOg~>64nb+5?to-iVk9G7*VH^>);9FL4mv'
        'S4(R4j-n@L`7UdshP&^BfMkw&5gihHf|qO;&T~hW;tU!sEGwc?tTuW}^JeMKX^I-76x*^*YSfZaSoKm+aDOCEq_^|!Xjj_i'
        'I;X;Mlg=e(AeX5nEfK^Fy5)Io8#*A~Y+-1;5rlvnl>@&}t=^=swwJP4qRTF35_D0vdu6V>FOM1#adMCXoa^n-hoSPvYN46h'
        'PBk4zf5a5XgB))ac<geG?5AFNC&EihWMsF1yx;&|9?0nGH#9u*TE)$M_)&zACX@}Z*~e(GZt%Ic83{NmRbO%Op5?0radc)k'
        '*x#*u_6F$v>e;VOue)QovS<ot;e3$_JfK#<(wC)6DDKK?i-LsEs#V3tI#|k^Vb~;4wjbJ2W~HdmOEv`!<(s#o2_Mwuc_PQ`'
        'o5<@c2W^pZ901o44%$bsd+wysos!9Z@kp$mWwb(ST04|O6Sb#Z`V2JA>;Hg@*HcXtHw6MZHiH_8D8&Jp4ZW>9;MHe-M3rmW'
        'g@Lo~(%tcWfdQ_5jCF*%amjjsI(PbX7AH|~KpYSiCsu$!ND~*<z1rb|N3)nA)^YX9FfceM@jY(4C**>fK2y;!6-HnycN^Wa'
        'CxzNcc8MfkIP%BBWncQ$<n+r~JDhlOQ>2DZ2iElgvEi42gEHjtg9OCNMq+90MAI6ay|lM_aq!B@+1i9_e1Qd8_R>KCYxbs*'
        '{r(JE5AZiC6-O*Mgu!dAyK3U3KbOtOM35q22nK{gi(m|a)sn5_XKGcO&w9Y&-AKC+UFKpPmV97Jp;8wy-T&m~_1{8&$j;h%'
        'yTil(fKuDZgpn>fO1~|#pGG_A`q(ulFXgcuoPD29b6x?Re?}zqAy2cnqlX+qPT!7{l~hxZng31-$YN{ut>hs>Z;Cjh9B>wP'
        'Nv5{CXS&4{z;EAt^iWdNIJneBQW<FC%alu%YcM5+UE$B(Dz=m4>!1w!0F^T?@39;7Yo-DvnUm)#Nd0ANs?AcEbl0HAj$PJv'
        'sLnz}_biF^ECq#W<t;JtsOm=>Nssn=%h;c8P?^apbqQLP&oC@P+?q3rmX0Vrtki!KWx54X@Y?hu)eNd9-q_s;`p;*xw^vBA'
        'ie=Bcc&@dCElKnJXB_1;-bh>gtS-%N4pih!hOjqwy8B!t0`{dBzG{E=b3Gu_AZzV5G1oNM{qA!U!SThlr$*`ELtt>L`F)}2'
        '|9hMNeu9YFAxlrqPx6iDk+{HF*CyW5=Y$f>K?&=pS|~2mMO;6l;@Mr5ZWf6HM?zkjISyC!IC2VPRU_eITQTVg>V@do3{^Yp'
        '0lAC3mPyOLNKG|*eHb`GKjM^`@ouf+IBrzUY(_@KBv4tCn(S>`GbRqH3J9tLR^mFs`gJz2nSdCSVIuH*)F3~S*aF96r!CL#'
        '?EBRFZA%RIMpzmNU~02d4Nld*qZI{+zAJ|uSx|XQ*blnZAe<h_ZhB;wH80!ZVX2K&SVt)2YVhE-RJI$8OF!*#!K$cz$Dx?Q'
        'cB^Ap#^2TDp`}7;#(<-VWF1~gCae(J+6DB71|?e!FeC6cs(q=L>WLA!8utojLE~~ep*jJ!cBU^KtooF3qInQ~7Oblk3KU*u'
        'k_=<3F_f?n`g0Osf@X000b}-8$_KR&j(<dgoZB;z{BHQV_RQU$J7p6`;Pn3CS#KUz?V|9;u{BV-{Lry6>yOwv0)i?0J(T{Q'
        'zZubO(bkbmFls8vA{C`uWy_;V_t#idP0alNhyZHI(E?8z*>im~?<iRUK6<kbnlJ%N6o^=OViz$a97>2ng^w-SE%?9EFv1S7'
        'miGP;wK!1Svn!!HC+kN64zT1}^$CMkdOOQaG!VQByYHc^RCDO2zGo|$rC*4kG`gxhrm!4Crz(M4s3tjrWZo3oLN04*SgdFh'
        '-I~|_gY0WZVJJp|)_=A>XP;sF|6#n9<m*_}5xS%t8L3S3&f<@o&{=SYls(b+L>-0VDae0l-dzZs&@=gHK+uzDp#pXMy;U{V'
        '9a=3qnybLwXRTO0f2}uEVu>1UMgve0WoMB>x?+^s6AUHlUz^D`voqsQ_FL6v8#$<l+T$N^Y$D>wVvdW<2(}&uN5f>LU6pQz'
        '9B@URUQ9Stk5;<#ro?Em^m^GHHi{q*GoVc=?|&a>JF&<r%O5(9%`fr^5+%J2D9=&vsK+5@Hz?UtItQA`lA(_NAle~ISunE6'
        'Et<ws^P*9CGKW^+k3uw@D2n5^_YaSh|Iyq_ub(}DYd}y+n)%3s*#Frkenvwyz-zzh0S+90guZJ8qtb@EVbwqP_t|2co5G8B'
        'p&>}G4P3~tY94MsKRY&ipo}bj5y~AlPtuPByNjv^jVA{da@}ZM%&dwHb^#N#s*^u?96#$my(Kcr9nT5bo)kI!I-x@DuD6R2'
        '0MbXtbzyx|?^8zF>S?Goy|p+qg+em1MEjQ>E^x2Z?es{_xS|m9U<r$YvOsdK6mZd9G0-Zu>KkVEVt8jfMPp?r=@ecYE`7$S'
        '$DWPRLp7Tkj6W`E1Xyd%9`g_^6|$xpU~Jayey`2PxR9QiMKX{3diaxS-|gzO1Dxh=@?4G@4GbZghqL_eH;Vv;oPlGRt4Oin'
        '!Ruc?Sx;CpWxaVDxR_pgtCnmZ(c&0Q#oJ)DfN>C8?4V1ts1%A|`uHW5Rcls-rq421E4s<8`U@%&BQi2ICC=akY?Tq96$x+m'
        'nx<u|VqPTYAqo~yXed<=X!9283%swvU5S}snr?-#BX?x-+<0yMN}32-R_)e0rX}1wk;@Pz=bSf`*b6>gc&2cHj0lrEfFGv^'
        'TX)AGQhLxPvZm>0`f)x$)P;oVjjQ}a(py8%oLACM%CS2l?&dq9{3rM0vky&4$KQ@^Xt0YWg1l=Ve{}bceFSr4!VWmqXIahd'
        '>kYf@ojC*}rQC3o#c2lOy~aT!6pQN7Sk0mD2aZ~&DJZm-??o3}?&XXq72|Lygi14U&>{3|&oLg2A(~oTxD2DpOGIIp&@_r$'
        '@G&(pI!6AnS!^_%<BAWPsz=gWQBX9hik|gBIKNf<&z4+X$ibIR8NGEYlWvCHQ7=6-DE$Gb?k64oNEWEgh;xeNkT9~Byo9Za'
        '|5q2ye){a3N!0FBu2dxg%88l8X6tjf<jQD86{dE+V$?^cRJIGQ)?C~}YQ@d!tku!(zdmh?j~e<UaU3mWT;?G4eh#c~lkYTs'
        '?`;>D*<3x38Z>sE-sSA0!S5-SC{@rIR{tjf3h=Y`q##5cnh?Ql5*xeFMIlsf1Sk{IoAAcga^d?W14zUG*(^F-jH5@ji7MOH'
        'p_AH-PEo{&9Y9uH`gu!F5NlFklSLvAYdR2oJX5JnAu9(fKFiW&8CfN27M;dws@1%vLJ?M|R`qsdj|~^R!<zfFC^%rNqHRuz'
        'XsEx2rhrXp5Hr+#DD)^9Qh)<uH)fzNp^j_Y-H!OF=XZ@wZiL_a+e!<r6>V&MgC4?eFYi@q99g9=)cnqN_K$e4uZHe-g2SN|'
        'B%VZYy0YhcJL(*C1mK6;1SEL4wy+&#8mREYt!u1I6gjcfcH(9AsU0`*dx}l@?Fipj>q1{yy-i4zK<L+#yQycOP(pc>b&dc8'
        'H8IvuTZJ-gqLNMGY^Z{Q?I%U!N_A<Xe1aPTn3bf<3QY)+-AaG@4qOnU;vLErLTzXj1UNxr(?_|^Pi;0q@AC5|V_z?P8Q@^O'
        '>1ji|jI>3G`3mmvul_@}dtu>pr>*_VTwLX?WjFTe(kw~t_0aJQrLLtOI6~hX<#WHEvD>ff#g7(NqcctZJ$Y;*UM>??7qRFG'
        '@OHv!;UOL2EaL{h)QwEX?W>R0ARCskt;?t4n@K%^j3dUIPixuQ5P?hCp(gRVVj~NinzFxv106H*JuF_42I@4CD{n_5rMRY1'
        'tWs6KkeH{}M=b-Ce3s#W0bF+ujO4yJ3~ARAm{j~ySSB;$-r6NH&kyn$5!o<*aaJgyH(U@ImwNPBVv0TAOBuJi^x|<-{vcWy'
        'H+FpPt3(Z|CeiiOL+4dh(hUm2XURRS(?RXP6!GXlh|N^_9F$3D(9eb`*Q+Y0kM4Er&N|KWoQVV%=0<VLHz#~=-Ikr6s&SC;'
        'TOQ$Kk)Q=|D19J?tXkVyi2kAG(JV0M)+F*iE8ZKAeH~TfLxbA|9`dobcfiaIMRR{#D$3l6CsPNni<AvhU9CjHw!wfz;JSTt'
        'E2Af5?#jhM6=w6JJ+?!en0pErju0XPwK!!$74TYFJI3CYt39NEt*O=!<C^f)-O9u6;E?EU7m(tPZyT!?1{f=<kM=XUOAaoM'
        'G!Ci#boK_|2tZ3)auzY2>&$ZmS;5Ib5zwS@VcCRlF}#agRP%USxMIOaEj;p?T-8}c#d||WbKIVpa6&IaMpaqV@=L%ERLy;='
        '4DsHKbST3fPjCGe&>m8P7s>sSpY;S#ZcUT*C?ngZe&lRYFg9W5j#_f32&|rg^RA81liVz370d^V^3+$IsT=c@9^bRqK?(++'
        'G9y9*jw!s?I=rb0Oa6=64v2i0N+TchGwK}7C&d<o&E0w~A=^c?w9uThk_%j0mQ%sv8ZN`Nrj93pk~+hYYrDOt;cn8L8rkdl'
        '$8YpY=m=HuxnCq1ogmgur1?&i#3@UjLGO&|S+qP7&=lPJ)&m1vIT_9SS2mHgwW>>cO2M~VTEv2BpO>+k7&8~%1t|xUb1+r!'
        'I_hn8gbo_Mh)!d;LSi9eOUiP|*335#&kUI3S0=^&DfXUb-+3;yXC&9TXE!=lGY(M&d~lWcvVqWKk=qiUhA2{sy225mw+j)J'
        'mK>VyxsF+*pzqon?S%mBz9OnEJ*2H5z!3V;4<W-^xk{5P)qiSwdjp^VSUhm1nHKEhPAe(y?v%%c#R)VBcMocW4+w}9c*Qw$'
        'i$9<R<$GA$nFEzBuvKf(>GK756t%T>whGuZ&1lww6moDNom;iln}I*==u*gGbja4BZIxL`JssC#U1+NFW}X}u7S-b{jk7RJ'
        'wM>*=nkF9;8Z$VysMd7&tAY|Dl7$r2e#G^_5eXWx#^2O|f4UftNL>PzIS99kA>)p6Ua&s!2g+I^A~5}o>oq&MABX5(iG%Ua'
        '@8iY7B>))*Vwk|k&__|U?(MYP0!?^p1{AYEyFJRb3V?O`EYo7diuB!+p6-fQ%we|yfi~)`*~GfdQv@n180U&Ye)O4L8u)C<'
        '9}4Sc_NpJJK?k1m7rs|_Eld0P#&3vb<IkWr_&0&lnuM|r5_DZDeT8B^skE_Ds+dRbK?E~3m4=tVe?93sd?2Z%?1i<E4GQE5'
        'TA~h`6PorFMso6EZz2?=7(Z%RPJ|(OJ^;2>r@nZ1TnfM62*{T@*|o<I^*5P%{W{X=Q96Z+8R?kPTb6B?s(WuHC}B2>35kUs'
        'a+b*6@tc)~Npzo0&z4|$Kj4?WeoJL3x`U}hA_3##OZ5N-Iz~SZewK1gv;U~59y365r}xWn&=YrM696tpgci9n)Vhu*`E}|s'
        'wPl=BQ^H#a(2w0hD3B5|I)oMp8k}*DoFOX^P`gFwJnSiOo4{J}gv0S(JJ!!k&f@WF@f;UWlU6xYS%!?FC;`ik*1D(QiIA~f'
        'NFTS{-5xrwE(m84ovo@T)v~wvWLotrJT366d<$vAM<^ddT|5=wFi)?Qk-p?6vDIPdanl;P-dOl~S#0+9Y#wN3Dukq4?lnNO'
        'W(gWAR@Fr}8;d}*8PX~HD!v~TqdH76?KyYAH64yn4i%!|zeN#8R%V#epl<*RURXv3a-M=5?V=lTkYM1U&lel$RRO;BqlT|k'
        'zbmw<)b`7~x;ohu3CxMY(iT0(scV031)T(1%hzk(nYCi$kjP^$q7$3hTWS6X*cR8~tWUPSokwg6sdo?IUa=^wSX=_IZG(II'
        '_ha-crK;N2ybAA|{l%y1nyiJ_3RR&xN1ms-l{y+sT`==TIw`SjsNEZ8YRCM3<EW&AhFhN*@1nS#uflp_d1j}D6^}Ac7W!QV'
        'H<_I7jkkqX84MWAxuP#ynykBHYss;E#%@J@aT(r1nsZA*bIaMHxNQJ%mT~gt2585+S8rmER=q3&VK=~I$&(Hm5eT8ZEy7PU'
        'Zx!>}t3IksdrjKPWNP%k_4$u6A>?4g(Vi4d1+}Hh2VKSERnMK{-1{fDLf;yF5p-jp$5_HOA`z51Eh(5MQB{AXK+FK*kR@`|'
        'YmYY7OiVJG-kL4&PE^Ma!A%_T`o&r%|6RV4)+E2P$SyXlh4^2TYuJwgBTOf_Mbcqv%jY0@SjCu^x&jY>rJYNw&C`lra8ar5'
        'EQ#zGBFdl?hoDD3xW1XgC@t;ux>}0&A%RI(I}*MOae?t5*g(v!=>4Q)W|W<xN-AO@R<U-g3T?ezvAi-F!-odX_Ik#QQq;hj'
        'J70(9j(7eix=FN21^sYk^V^?Q4A_M{;E;l2h$LPy(9{WRg)kur*==qI&iP&yraMN=!X%Mp%Gw1!%1-&HMYZ38bHKmq-ggMo'
        'C{A2`5dEJuq&Pnd)jr!|TamZb5GA_Ey2!g)&#iU@CW3llSSg+cXCZinxy8I8m3YzNo82vOZZgW8L&rAEm!b!xZGEBfrT-Zi'
        'ztv@x=U1cY)&n{oxQz;g3Z0g=IaoZDIH2&ZnDvMYaDU4nY(EXnxrE;HTpKuI8J839TCPP_5J5?M``A85^8KxI%T}jF?WMhF'
        'i?N-&dLg5!TYx*bqT`~{4k3_t4qZ4aTOy7{2l?0%A`AV}Am+7E+iN*>ys8$JL)nS^2$sb%kpaS-<!aYz9_lpso*##E$^kPd'
        'HTP4l-{^o%#;g@;G3!}}QCoY_rs`x#g!?aPMx3?AG=Uul`g_Uv#NrPXI5|iiR31d4Lg9$gM$pT6xUg3c+(z1Lgup}}JxnU{'
        'nd17qR@i#22R4^xICxS=tz!s}_ACTcmco_Qp(7#{s3;`GejI8Qh=}46wvm8#WPw&=-)q?8TRU*_NP-tnn*$Yu4xjL&QsHX+'
        'Ho$dZ+!0M%`K$rhR0fo`YeXodte9!ZK!qULh~Fu#%WswjXQsBYY_)!y3f4+Bw}>t^ACDSXQe;RB!?$yCkgB<0&AXMw!rX^z'
        'j@{z>GgM}gxteC>xFDtl**h6CFiMTWDQGy#5=RkE=nz74-ESPP3DAi|DwNfyP%|~tz-)V_!ltSno`V!2;|tz7V2PP>PyThh'
        '7EdcvuA4Q}32P0d9dt(oEOwx?m0BdNVNz0*m|2$d00QF!@5G`D?tg}~EW76wDpl${&Ve;W9{wiqvK6F}{eHY)uuWCr2`y|R'
        'V}Im07!TSz3xZy&X9o=gN5A}aaOA<WzJu?V0$lF;zDo`>_9WUKv2z@QQz|jrb25fWbpd8h$ahBe=;hXZVu3<Y#<T}5JPgSt'
        '9jbZgJ{D;;C9L1qNPCY?xSXxH3>1cDsn}l=xF+&AGQz93TkU-}5*TymkiL<m6GlCAGv}>NmOikJio7op#n(1JWhh7U@wtZ7'
        'q84=#Aon2%d!PkAO9$x3w$PqPW=69+pOthUtD+U3elI0dYDrhTGRHgPq9=G6GpKQG@$&7$s2ueZ2QGX<)FOkcNn7@TB!|=L'
        '{q0gvG1YqEq!TCgGv-Hjz0MXfS@bM~a6l-Z4j7qYJ>Hy2k`-_YEpU&1L>5A<wPHFKXBHMfTW@rT$Zms~LN$-WI?~`F18nL`'
        '`+@AB&e_3zODYxd+Q`K%5qMDC4oo^fj?G4=C)1{zxw^6TXqgvkA^tKZ4gHd|T~o5S$xp<%xF>xd{On=kD(A`qOK(=<(49I@'
        '9V&d;7XS{Av%#2%$0Uzm8?IF{q`41VdhzPW6XE?#e97uVH<=k;A=E@Sac>0@{q74h6iF@cBHaqS%Wl{;BciK};hVGV0n`Yo'
        'ot%D!Qr>16_#hS0l8k)+^?ybt1Cl#-(cU{W-o(&vbP3XG74r@=wbAiMYXUY{uwfBXDK!wzon*#<G5LbVPoH1$**TZ<YkyIr'
        'LXU+~^XL@Y`i|piU91{%zFvh}omF{}h?i@7mhov_88aL6VlM^yq%najlce?=v{rcUX=46Q1DNhjL*9uI0XSVqa&R__B@*!+'
        '_{BtEfE%*39}{;r+FO>J=>0uk1c~dWK&yP?7>ku&xSf>h*Z>196qPcsT8TxZyxSJd3DDh?h8o*tq`+AE8-Ew}$+-|`)YFZX'
        '^%|~`VV%mLXM9GHp^v`n@5uSTXRwmo|6)`xr<wfN$OOy@*6VRiW4vh0p#sCsQkj>!;MAPmqoWW*5ftlx2jHcldpH{enNExm'
        'Z;r*)q|*{^t<^XQS(%QrwmzZ`OTs3#avMtGm<d{DSE968^*vY%7HD?3YOxkCx9Q`?{8F}<TYMm`YxvC3Yv?I$>@gW>YH;AC'
        'IPB^+_i{vAbz13O02pQR3S<DWP+NdI2ZpAy`a0W#VSi>a-gU#w_r9vuJVRcn;DFCXVknp607LsZdDb-~<CRaQ13f{lxz9d5'
        'mX>RliVGQXk0sF@g8{P4?KEpCBMMt%X#ad^#idlU)>x7NFrFqO8R5G6(5|T20I;bQe|zQG-|ZqTbqjS-W|VOk-C8H9>`8_S'
        'W*PB2a3w2uDnhm9a%!v!Jse}rhWiCL4d=!VO|a{rt=AAOPQ%+tMypGg{Jp0QpF>22{oUzWlI=pRXbQYYRkq(?(3o@*hYx}9'
        'vJ8~p(3$E$0MRr^6^GIYfRKe}X}WUCO@(Q&$CU;rwjUhL=m#+8%a|~Wh-96IZovBuS`^B^&G|tTOsFS$L%2Qa4eJmHIMI8w'
        'L4sSlE^DWNmFJS=JRUuxacsu{Q9-e)J*#4^&PUsJ!{M>O+}wMoK=iamPYtli%E>?sKolYTkBbj_?YGOR_$`|ja0o4=`XHq}'
        'vG|mog#>APADh<|?CzJD6T%;gDyjGH7WkO3YTNC}FoZ)31@v-z$=$QGaqdOwe%LdPo~S%d2hmer6QYFLy%Eie77W4v%ye8r'
        'dD^*0PRo3v!y}TAbxX*f_%SLVHfaYGK1(ap8K7;9vCwdU!VZChsnIhW+~1RqMQzl16l#e^xTy*{#1Lg0anH8Xjhm>pUIyr;'
        'XjbvWXDbCw<2zJWXORfH@{ThZqLzP%>xe>4zJ_)!L(xPVD@xWvLU*3>dsOBv51$7W!NLCnaBy2#'
    ),
    23: (
        'c-m~e*|H-^jwEUTY;lt3L}XR>!^oZg|Icx#D&S0!Tho&n84-u{#SDf;7c&nVWBBm<U)#s9```J0p1(Qb{<C4>_b=@J8#{k*'
        '5B?Ru|H1z^o`2sz?)ZgI!w26Vlpo~---17!`3vK};{FLA)1s~+f68qRe2?Ml^UF>Dn)w-Pc-+_Ik>6wazx+ky)fuk_KX*pt'
        'Cx$-d{=@qd@&oQq@|C}h%hDg;*L8p39Q-c)!2JuurN-OyPx!z44^RG4UQQT4eT=nm1Hbomhv7o=30VDEUVPrKo{sU0aR)Z|'
        'CH(XH#eHA<{%hvJFRhzc^|ywesP(V!N6OpKWm-Pr=c(p<jQXSJBY2bill;<rC>u`=KWE4F7e}rF{%rovJMhx*y37{-Qa+>n'
        'B>dO9|7_jA#B*L)A^2e}I4lx;cm5T}O1b}j{`Pdd(K&eiy3PEe`?KTfRWY{lk=~ykp@$Ho9vFWWxpde4o^YkO3SLI=NiDpL'
        'z<1P>(}KG{YvaEhi@o-V`Ocrezdc`&EqCpP*w?VH+Z$YKyqdl8IpmWL{rSYhGVQkeZ%@4yt=Rm7z|VWGWY-Fes8w`-UjBN|'
        'yj1@&w^|$b`s+_}K50IH&~jh-sGSe^z7RdFbFbRmk+!f;^Hz=D>K?s7v10HuSk)F>*u6dG#GB<)n|YNPJEr$bzn^^I;~gu`'
        '??u-?j321Qc`x?+iFz)P@zP?ypCMuf*GN9ni6}6P`v$K|QD|Zx;+KI9JFdugcDPOKz6{4Q$hW<C1rv|g7^G$|B*nV=9>?|`'
        'dh>aI_k&ya57}#sXQAUg<R$3#@-xF;Slxz=qn&;K_~jdq?H4z{1J@f26c?U|Ud61R;l{W>|H>Q0<2k__AFgeiYa%LkVZl2B'
        'A=etizvWlm%gPxTyl!*ooAMFezj^iMLL8XfoEcM%@!Png@4&U3D=+lzxlZ%1ys+Udqgvow>%4jPYyM*L>D^D1OC6^X77-tb'
        '^L5?-a6fqK!2s>XyVLu-f8zLLEXixmeY<eK7xziN=-`d!nc&<zd{0<Ofn&<do;_L5=>AacqNrDXGS=WW@--;h;MNhWjQe@='
        'Yxp?~fjgH7Bmd^kxmU@ohvNw3IzpYt2QJFExbNo>IE@D0>l}QzS|9l2#Tb_l-$U1x&&aU0?v3J};Y{l$|Jo}r_JyF4KYjn>'
        '$rRjryDQ%077Xs(Wq37wi+o`jA|rqI{zvflf_ro--0J4t5U2cEulEXCxxzxrqrTD=SoKiyMk4pNZ-l+opP|+4yeftDyu~+;'
        '4DLZJ(0n%B4|tXnPwX(K$n9!*Z#pUS=djZBe3dNWn8`!)vQ8@;KX$)<T*x>Ke5L~y>uVi6d%ay;$nZYj?`X*-*tdUG{xx#-'
        'XD-BNFnC3#^v&|Bajd-WmokmfYJ3nad8dx&YThZ`oS_%WPr0w}e)}IB6MUq(K+ojbxtIC8AM9oz?n9liR=dTxIusso*{=#+'
        'NF2;-L3yl<WwH25ko0+OrNCZ{p>4uvQ9&Lbhg;46+gMdALqo=_8N6zLA$iItH1k|gW@MG}VT&P5<hn&3JL2Fn4p%5n%{i6T'
        'GOam-$6w^Sn{O>G!|yZY%0CHi&3sv01$t1qVf3brF_kB3=)4HVAwD0S_xCkidoo?dpWcs*r(s^uLQvo?zJKH35f7yfQ&C~v'
        'OLpNeFWjx?-iW-KnNMB`S|~bU>D|A$@;T(g8_c*Dj%QOslHYMZ;_2GI`Tvg|E=vcmMEi$z0&@mFgu$>i^I$e^B8D%d7O$}0'
        '%%*sn$;$opXIz&~LliLj_kAU}<$kh^-S^_c5yqvm>m<WsaE11~fyfl5lWK<TX<UVfV>$t`_v-_+An{w;Ky_M#J}7h7>53b*'
        'RrYw&;oJ{ed)U?a>{l?CQzn;}f3b49A8=>IPj;(&#Q_*kj*k$J+(q@k<U@5NL_3BeP*~^t!G);pxB1uK4Dwi8!E~nLYM6D%'
        'VsHzj3HSfj&YhVnFJk4FInpgVOy{sl7SidTPHqfIt5)0Sr!?l*!KvH;Pk8Zm^I*d<GI)MF|3eGTS+OY{#*N&y!Q`Q2*Zm{E'
        'x<5NyIa$u&oxJjIcD1EqE?;5hpFXwDKe<3(k+H*bi*eiDfAe(uyys9bXI8=|?v+?#wNIUop^R@>rAkPLYi(!Iu!08{*WBd!'
        'rs~*m&SEc`@=fJE!DU-#;9U=62hI#S_S8bGOY(J1z2t3`vIQ>PMm>}~Og!(*^}-aOxw26p>9jpsZTF|*cUG1+UdfX4Qk9Gu'
        '?x`|P8-I9cMYkL(C&i=5Guo?6&FH}p_(EEI^dRxOj8VBNO-U!7^fJ|YILUL<9PPVlpI~L^jB0-~;xPE(06N?Z8Jr{QXq{^J'
        '|DB!NfM3N+TX`7S&=Z;ZkjNWY8#mak35Mb@`>NO(l$cd0I?k@G_44{gwpMhPZ&PQlYZGj~yLy`3MXczf4+B*KUQL$!88Z7v'
        'sKQ}em&g;W!U3B{y6!-QWm(?5T~V?+2TOY)lXlB5#-}hFVz|K3&If0%53Pri>vrw>55;(99#~NM(vM=3&V}4$8;Q$Y+F)3t'
        'XmaU+tF)<fT^SIMeI=6ovE^JYwQ=&vyneH&sPDtR+1*+ix!bZ5-P<aQ=V9Sbb0$w!m2y*i(sll@BFJCN`D6L4rYe42X;>bP'
        'Y9V!!porl9tfWe&`Bd`l=vf%M6?s<(3rNQLYcqT~`(|s@LQ=ONfB%!8cQL8wvCa#eHW5;pKt7!nrV_8Scq{66C}J&!Ltm9K'
        '_(o^S-%}kR=C>=~=&Ei2a&0Vt<H1Lmq5i&^SLR~szM#4tFGmrT>!SBk)|FapiZP)OI@Rl_-8<BGVCgs2LQ?w0Md2(<u&7Yj'
        '8XBJ}{CId}sQc(Ot1S{-5_oJ%!IiA=T4t>;hQP4lwSe$iPE|c9@H-pg&NL*o>fBaHotfP+=?sPnwe+f=X7x7J6GqZqYe6}a'
        'z5)NW1}hqbf?yqRr<!>vqHf~Gz8_rVP7IYGUOiE@TI;UROi=B_@EfyAmOVl>9S_h7Ry;WG$8GPSRbt^fU{+;LRu450&b##('
        'XqdhD>hO^(-@L_pe4>ujasCXod{xUGWwsGlRDPeQX{hy}#HV|>JXu*a@5oXk6Ldq*mtiR~9jw+GHmY*0<!E&wP9hhGh{>b0'
        'it8{n3u5cAR#kgHG%WZxuj6Itt=EB})7^1ec=g?)TlLv`K!$)a0Wa)~ZkYw93ZbOM)k0qUw(WZTDA;-ip$67a{!(2cJhCg-'
        '>Z<~SV-AoXgdSmTV+Qir6Y;nrcV>d@EHYLh?e=b8IBRa))7fuMIVub*E$bV;5a<H=^DFOdUXJv51yf@Gih<ftZsRL8t__S$'
        '!Gc!F)KVV}4-lEB+Hz6LWAr)BbUvE{rZNY~S2iH=)bPl24@59mtKghrNYeqlQmd(fTSYo!1kTqSRl6KiiAV`}A)A*}r_1vV'
        'U(d~+feKfeo@G9r%{(N7cYg8Wj-R}6gz3BiXYsEUx6r7Xqmx-a(#f!dK52FM^~Y5_2HP%H4>v1Br3v||6A>7TeIbJ8g>20z'
        '!k(qikipu5y)XqP52g$Xczns&i+M8fCH=#m*F>(f5tTi+L3|x`u33@k6=VQMk%m;p!&R1K(Z&E>=g-bzO)w*=C>W;E)znNN'
        'haoQ|f}eHooHa4Y&?9C*t?n?g#kq|)x6wvhDt}R&4plgO=Evp-UDo`u#l@6yo>dN7X?G2E^23-$YJS7Lg|13)-gp@*!TU$&'
        '(K%q%lwe-YSzx7)NDS+k)*j1SInD{8_7D&Dy8`uYO{wh2PS$u9Dqhg%t1qKwKeo#2&CkP%LHoP<FFpRjiH78PyGCaS4H`RU'
        'thPCxO3RF^Oii5{z?$ZzRvo&b?2W(9kK7s_U3`1YOE7-a$MQ#20*6``{=HB0G<hQf${6O~6Un27IL?G;u$74me`D&&<g_x='
        'y{a|%EExh{C~Fm__}kcxNGlnCYZW^RBAjRUe_U2mg)#nXh==NXXCscs#!+?l3~3g-O-t>^$VqVbCMz&a>k=Nr7mc&J!s753'
        '$EH<NRL`By6s5_|-J^AhU9%@sIs`F3iiKB=c+KuKn-h~+V)a3}lJAFjE&dk%Xd(E;($dO2qIws#PU;>*EiRmKn`fk<L+6Nm'
        'S!6Ixi^|K~d1T{)u7T~nd4o}h0rtX*$%UOSX4LFRea!poUN!Atdi0~YO>MHFSz5-goDST-+}$N|wOiCH%)h!2vyT0Ib+oi>'
        'r`D#iW5{E5KU0XW)&<rSa<B_sG^Wz0@Cj@!WvOuQl!a9ju{z9z!b(PKOuEP14SPU-fM=+;t@wMdG#^#<GB?o(R}U+bhHXRR'
        '?pdeAVt`VTfa`l<hPCFuTEvcqGJ;h{I#WqHT~&Oj&SdlMsl>5a52o$R0LSd{FymZIy#Pn|i{X2yBbdL~UtKq*l4Ihohw=d&'
        'bqY6gsIls1-88`eUg~FPR2{BSakYyTXRfMsV{r2F6c*hx<1BC%WMXh2KXF2^p?X-oSe-YuvGae(^ceD@n*3TnKOF^Ky%4Jb'
        'sa5v%J!02E;aDp#t=l^Y2agv{5P6az5-5#F`sG`%R#PD#nvHU;UNsCe&4=#7p4WjkR(2(qpA0_E)OxBj=1<$$k!i&HGPW~E'
        ')LFnacX;sSVYOpTHh6o;p1b#A%Qde?Jw>lwmrEnqrsX!{{o&QtuoJ6lKc~(ikO$vb^_&hWJd%mlj8$iOe9io=MtL*y>P39R'
        'L9Kq(6y>f%b16=Hu`tdRdY$SD@T{Mv(L=D!bSZD|_@6lp|38XpQ<2RK>)23cx}V|1eIOt+Kv$`9V&8Lj<<0jytJuzC>`rL6'
        ';@ci|YG}N}jdQBoz%kV|x(BPaVTSDt&3kuW$dsK=Mjb4s$rU$vv@jXM4lWdwRmo_h&nz3ieI>`MDq7XWa<&1mpVu9^PwwaJ'
        'ao@4%Jtz0(3MCZzdN-0LT*AOno$qN(CG_j9Ub4?8{2K>VIKA$yYFV{Uco;7|5Y76uZt~snbj^5qF{wif$iF7})&mPxO;x&n'
        '&o8m_mWG0(@e^*nVP_yi4vetw>eHC-t&9dIOtTnX38T+0I7@d{pI(Js2(4!QE;17i;p;HRT;nw>MELyRwbu-Ym>2uH$HKS_'
        '#+b>)U%7|%da6DM`xqP5(JIJ64*vw<Q>$dz&elCb3k$&vv^f!e<1|rQX5&Gvn$mGh*AoW4cgL<B^Pu8KtENz4Tis=4Z&eTE'
        'Y0X?K_nja$*qg*2Vo6??0C2f&*E#}`RHDE5+~&1EhY>$muBdIBO*d0L#^!qbYx8lqk83;ZuVuVo5ikL#Q=5>psNAHk1jDyK'
        'CpcbsVgtH+m9r6KazW6+zW<JJdiR~*yZ7FB7dpp`u-Stb=412n?I1bfT6h`3X7`^mQ~dJ{ES#@kI-V0!yUW!4ob~H9gf;ey'
        'obv#N<3QUDfsKibugdS^XYc}rkVx<Wt5&q(V=jE^MbH&GDy-S>4ZE`acQsZ_QDZ8>&ZgMrNpgSm$~TSKH74%aalQl4z52eu'
        'I`^Ykg`EO|U|bw4-;4IOEi0zEH0V_sqD*$q8c$>@mWKp-6lgMNkTrDfp&_vri)Z2)^VM_YW7Ysd>+Y@ffJPaCD!!@Y4sDq`'
        'G*2Gg1Lb~J&$jhk1i!Q@?FNx?HFnN$oH29@_HeJC!NH>%2q?DKFbzdG=Ttxn+{rw%8#y?R7lI_h34=JpVt0ob43%D8jn6Rx'
        'I>v*11^mkho{AL>cN~Nk@>QV3%7m321f9wm(qCJMFZ7M<6kbMHlgY!7X_}gXYE9xmLs<vd<RZE<!>h4r3gGI!TL>Tmcx+UM'
        'A6HkW>-}P82xPFWOO&cuot@t0Rcv!39Mpx%JD92Ta2NUSOn8oSE>*(<JegOW>@%>@oO98s;}PfVC(pK}LMb#TsrESAb%Bk$'
        'l(PpXJ3MOejFwKed}E)i6SBm)7v;>Uq?(mLirk;S)o4NBcyUA%YNfn#42y$VZLygP;)>2`ax(EgT!a{H5%1uIwcFdDekm6h'
        'MjJ*Hi)lpQRX>k{s*k6Nihsc)l)<~!DM3J0oi2@QD~j>Gtx<3XQ?7z~LS4^T#1E(p?zuN+HQe<R6&RpLLPD#Bi-&S2e!}|1'
        '@i`jd2iWb@>P0s@OEa6_T~=#MX=nM-Rkv>I^1>};`D)Dk3yrUCrPuUTL0sK6U1_L;sxy@Z@kZy5tC!h15x1R3bO)5piHXKd'
        'pkBGqk|gfArqyWQSV7uGrKKi3cm{+Er=MD65nb%wxkVtF^f;4Kn*7}}3!=+D`Y0stg9t)@mN!ZaEH^ZO!MR~(Ha-AQ$u_&K'
        'U$)ThAG;oS<>6KEDXfA#R5ErI4A-?lIb2{<jXVd2Pb@$66bTGM20Xo?mNosu8{SoPF6ZD&U@Yabm>qLKkTsUZ_AjihYkt8%'
        'YBq4;kN5z*`=gAIIF0P-?av0l2mw&-vJ4=Tc%i{_akKo$kKUNOF#0l+{4l&`069<JHL9Vuwf9eg_omW^I}lC|J8+i|#7U(('
        '(wi&T{_7HTXlRF!v7H5wU1-hS7kUNCwM!kloIzp%U__ixIP5DJd1cNhR5QI1p#>PEDYAp6A5$yCY6ze`=C!*EHLYCUc-}D7'
        '=D5=1nRK9a)A{ecC;y2GCsisr2hc%)hAXGBGa8ODD-S;^421-VLLm)Ju?j_t8PtOyMicO-=B2LY5umdNEqpIbi6T9l1Zs!b'
        'c+i@Y*%MKPOVQ1RX01#tM+&(+iHs8UpeEmXEs?(&d=2af_=A_rNJsbpcb_#jl`F#3xaqn^xDhm_nBUAs{57&KL6d07WD?pP'
        '*)Mz~R@4%9JwM>!m6-Zz1Rr2!P4Ag@rfXxa0vn^HmgVGsD`}iUQz2X*;ouAEld(0dnMJP7#xo+}!@-s99-m;(ulp95?%iKJ'
        '8K3RGkVTLH2KL9kb^#hS{MBJGp6mTth<rgCi+rO~uii^;y*u;YoP#HRb^I`}Edt203(l_2ik{^#TpibXf2cfJO)P@W=94T4'
        '43hW+ozlY3tB^+l_6kAJx!}*-F8G;Ru~Ru305LhwXW<~!7O_aV2(s@XL{b5_@vF(?KRAQ6!u>Nj2#wbSfalNcuh9%}eaLO+'
        '(?QJ}%6=W8d%Kc$%`q^R=(9JY`q*AbTcY?))dJhY_rdl%R4zBktQta5(NmpycF|3v12EL;oKweF1yRHYuQtEo62|>$UvjAR'
        'G&l(c$oqX`0EOokHDvTcQ!PBO>-BW1SXc`hf}m5dp?tzSTkUIQmg@5|K&{6Ahi`IpO8J5>vh|+C2#^_6`FSW6N@sD`p8Wgw'
        'V*ZQ<)1Ww<$eVu!@6}kF6FQKLriu&2#85Nd!68v489;kfTX|;UxU0*|4$8gU^3#xp#aExpna(f1gB>cDR(H4fe7JcOFx;nT'
        'msT@ma#1uMK~=e86+WlZF#s!`>E1y5Eh_{Dw!3O3PNgZ2E*=;*wGpJSta|Wl^W<e7R|6SyDE47Co69QxF`SyjxHjd8eHF~m'
        'tH^W?n$h|oDkQ9UgfpjL=)$0ZqBfbbUL16Xhgu}mxtdO^<{mf!qc|%w)Q$>|r{0)Y^X$C{xEG@{E{(n%bpcKpD;Rl*p{KyD'
        '0NHu5^{JK@Iy=v^Vp3)t)SLQI8OlT%sQ_BK_tX2ms@_iu+o{9Q$+HpFhHb<+1$RJ?#t8ykcRFU^$#G<_N@Nj@1uV2CCF@ed'
        'A?J`giv<y8!HLMwRTPJuU*+X(R1R-}w$=JyOC9Uyc&?@Iq8u4HP&LUazACt=ORQfG;X9pfe27ZghHV0%I_p1F96NiG38ZHJ'
        '?bUdm&Db64_{?GxHu|~Srpx;Z(H?y*D<rGX0Hb+(z^)g&(kkO*JRuAjBjkUU_mS%Z<xkQu9IvC`pp(~QZ$zShkq+*^yH7lj'
        '@<J;XFcY_zm=R>|SB>z`D15Le<jNU$Sj}x*$4mvF5Em0vI8L?;`hv2@N6~osL_p=bvvIWNCi)b?5aKn9VXVOUJWY(<r+cq}'
        'f)3CC5)}`7*VHjsqaeE6KmHdX<p@1*=*+~f-cw;8=8OV93wwkrKnYlqII9!DoQ+$7vnPR52^8B^>ZnH)eBI2AFS1?>hEw=$'
        'T|)@BN5mgn22Yntx6TQER5H}l%Ck+0+!RREMWHVOZ6dIN6OLjOM_k>nckTKqT=iasO=UwN@CR$_dh@)Qi}|%qSv(@{PN2!|'
        'd=SCG5g)u86kTiG8R=f5fzJi{Uu?l-dvX5YMPGy=W{$Km%nCF){oNH}s4TWiea~QScpnG5s>vDwE#?L+G=ZVWvwyNBpAj&s'
        'uvAo6W_qIf02s)N{LV>5H(Uz*S8UDM#KycMkpx9t8Y;@Fck`(lCi@(Y0AKwE-!&Z1IgGlyLuJ4e4nyxcl*f-fyzs+(N?SCm'
        '<=j=4r=?w^PGVzWGd_0~v6w#!#{`haow!5@BhsxnBVIsl59c(>mp`Hcp`zV=c9xmtW<90FiVZa^*H9i-D+*IH2;t7n&Zf{('
        '#eplYXUt=lsUzy6!aKiQBp`-R<l2pj-ad-RohQ`?E4Wf2#!PlNjQDf05u=*?!V&M{22?@6yzxE)+~AW}<4EuQh16Zp>g<Vo'
        'e*}~b@(zmbHj$p(_qM}puExlH@a=})8E47*BPVQ{b4IaHt#W^KHwXYzmhBu}23w{1)f20FKEOL1Jr4Y)j;hdoZ61Pd56z4?'
        '%5HM`BXA)yEu=M&EaOsV>60|&Q~&^E9;`AlBY5G@34JPjxG9_Tg?rc&`AA~dtXngDC{c*~p(6*$l)cQppmXG$CBiX>yh#CF'
        '8TV$fH3i&t@x;`zLRCA%8k^-gjN8@AeJG0=z1C3q$1y|Ufbq~Yia*GtcD9D%>DF0-+Su^U|7kw!(GN|TMaBrPyJw*<EHT%Z'
        'MgwR-Cmb;I<T;0+?K!f`3Eb#LvYIa2w_vGO2Lk~WJRkFU@eo@MC4tG#Nk{ywC%i>w1VaWxU?EEM2$w^P9097Ux-+d<GuG~e'
        '=*|-&HaSL;!Psi!PA`@^kmZ|<4~hn;%+9ZyAAeYh<4u0d%SqpuRX1ybS3PHn1T^e0UjjC<+K)MhaeI_PxH#{xyRYeLN&r74'
        'g1pguD2u3G2PaYZzr~ih>#PUQaW*Jw31ydAHK)!8BvLjpuF7)}^){m7TM6J=l}tH=9kw8*oKK-wbDs?Nsr%v~u)Zj2LA;Py'
        'DtB?LLbg-mqVa8F%Go|VzK5WZ>dPhA6Cvp@Dmv`Ugog~Uyr*r}vs1We7yT92ne26+@70uBs|I8Zu7n|B{}o-e(t<%(-3q0A'
        'C@fJdx2f6_B_PHk93e_{r^+>qFbP2LXq-L%!9Hd&k3p!P?!udHlGel!e5w@}h$ElwX_6ls><^*>{q?YV<<Q&66|+r%-n`!P'
        'O9*m;E|3hIY<!D2c~}1bRi|d@9Ow8buX?3;f;I^$FRCp`w?vAK5VU@{SWq}hQeapA76qy5RaX-P`RoQF4%t>AY`oN^iroqx'
        'EoXCoY8<%5ogEKt>Z=GVepWUB<3X>@M$%3vcpme*JQkN9XDtjEh9K&CM4%A87b#+oGDs*k*JIS&k@YP9ITh%)i9omrB6p>J'
        'wTlqv?!?vJoi|X%<b}SZwM<u*@d2De(u`aLrtGZ7xXuz@I#@>Bw|UkYrKy6E$&gqA*X;|EItm@Y4G()7jEyA~`(M4%yzp=y'
        '9r1{R*m$=pPzCXt0_bJB_*4v~E5`nU=x~Ib@tf<fQ!Wkp7SF8v|7XkK-F#A|;@iYtexMf__-CN`mlX=3zK%W|8CfKtAR_S*'
        'L>?6{mbE?h`kz@%;8ltGD;wt#k9fuguE#=$YIKf4R4&#WqRx*M_G%%nEMOMie5@|)xlKg<5;jpxL4eB;oJUDCp1O!3K$E+u'
        ';6s8G0K~aoTM<TxcBzJncjJlOSke1cBu0>+<)b8$)P_+4W!oR=6U6sRTtp2k@2A~){HV2!Ddh`EQc#U!cj`P*d^m`sD<l^8'
        'A}oR;5?Ej+QGzud))6=i035#1b2<&gM3n(xC;~_RJ%rR3X~$@up~Xj?1F$PD3UmN^xC_6`98nK6)c$ftmlZ9tR-zpSJgNc8'
        '6V*UZMj81=XR!p&jkH*c5qE?ww4)Rz(E32>i|@be5(U0`Y*vD3MI{j<HCszl#8xUrJtzwj<KN3f!pD|h#B1FTydd!2+=b?%'
        '&-Fjjv{GO5zQKP6>VAK7p8Gx!ff#IUmV|~n4if&ls5umB83TvBdQ0D1{MSg{40W~GFv;6^$9|vARibd4NbhDNucoUejjG&K'
        ')M9YD_~l|-RvqW15W`09<Rc?lpih}CYC0AcR`waK*zhHu7UR*HLugxGujN-Q-Kl=Sx3r?t>mUHRkks7UstlXsFHw@!ZDUpZ'
        'CNTa|^I@XE#|d{R!4PPBuO>Bf9*?PePF8{(z<PL#LXQMl4dSe%sCKwxyrg!J@or>2^+1UKZL(05jtAut?o(QfW$GtR0ku^6'
        '18SN$H7IYmH263|{k=23s@qVw2*5f><Usd;pS@dSqo7@w4&iyT_dRRAwb-Prq&~0US7o@BESE_P4sR2aDp%Wm7EYZ30o`-d'
        'EtS3D0g;Fj;wlS!G=$d`6_!c5B5&1+7x%f8UDOkeN_VxvBVPc*1_-I<_N=eBNB7oiOGHUFS|eVI)6+-1y1s>S6eb*nNEC@x'
        'tY|ATbUZAVdpGONEWiO2@24gr1m=laUNgy7R;!NI=-xY~J`&k$JcNItjM@AO3b7SnIy=mLu-XF~5yD)M#Da}I8i*zar*5Xz'
        '7cEL;Y#xS6Z$t%WVyMVXLO+)ans5I?^}mQ6>l;wJr<Ajl`A4zyOV$Br1~vY+qD={Jdd+>FC&?CA4;=)kxKD>DwU$bey$f!&'
        'a*Jg$9^RIu8)G!Ct{4y;`I_jmF2G;OgpG$v!vrh}Nmu3ZYwDXaZ?G0exV(U8^FaibVC{3CQ}e6tZc4jJu-nbXr{$mllcJRk'
        'EJ@u8j;i&#dvb}ESa=DnvPkOjoKR%56`)L#gsT9?^J}>7{v|t#4@5s@LzN_o<XS8ZAv}npe--~WkwRVMyoP;2YG?P^s7i=b'
        'ZYsWnP=h}SV{qYP@RlSK@GX+7(l?M!vF)QHP}up|Vtxp4wxTJy6>pwy@2m!+3uKuiess@r8Nd8{$owr6I7=Lqgv2dme!bHM'
        '>AEST7}FUX7W_Euk-0-PvbSIb5Svz5QZl`J3NuSw0{B3+Rlh3Csm@<CMZ8FfTx$2vUldHRs4cA3znpNgETY!OdiYj7Fn2{8'
        'Nr75x=gcjUu3?H{_BF;>x-dw*DUODuefXc`ka@!cAYvmZN0bahLAKbfk7h~p#J7TLm1^7qNFq674^5G6MAZ3fdCPk!vhPt!'
        'HP%h(k|WJ~`>n9o8jkE$7i5jVgPucV44PBV3=yq$b(kDVA`2|?sYHC=srMZ$j?xi(;oK!DbemvlYiVty9G;Vi2gLIP@DH7q'
        'Q(#T8(>h>Ja^A@9J28nqll0?wNXn@5pR8g6S0#eFb}-A+Y2L|g&3J|PeRP0I#i?LoC=m{F@C;{jG)5!7`bg{*u*%Q$<&rFB'
        '6hpM$UOuMfLWkIarkgzir`Ga!5VDilH<<9OCCN+)sRWhWh;y=4yo6-40HQoyP<|VqtcW+cAXB0{{hg15(PVX2dVQ`G{9{_@'
        '0u|R0IkjgFCO&bVc`BX+k&?lEvzd}Ebf$rx!yJ7|PK(Je(FrE8(}o0$$&(uAOc18vok;1Gjps;5HNhsO2t@Ns6_52@#gnT6'
        '4!Iy}8ptLYf#phUxM(ztfo7S6A{Eph0+1jQHAxWyZ%$G2pTTq<?sxQl3*@dU!~mea&lIoGG!XI5Hr_x)K!a>j(6prf=2r#O'
        'us?sG$V-HoM*UA=IwhM$AiKBte5u8`5n(Rcn3Q682<+0_hI&M1httIeZTQK<odvRGP{nYQ77jT(4GF+2FByo|kzgg}g+55Y'
        '7T|69S6`5DA$jnw#9KKNd!9OtCRtaKd6cCY1n&h9zO1T+Y?5V_huU@(HO&OusoZv>lFUbT_ITj4jVQRUWnpktG<|kA(eGQO'
        '<*BqVuVXc5motfh<}-n9xYHPaN?DX_^^!S!BPPCD7eK`A9J-_DjHc{-L6sOq!#*UuoMMItB+;k;ag|vnDM^a74K)?m+e&HM'
        'C{89-?KX;3L@Q*HrOt!c(}*hy2P8qT)HzIC6Crd{oCsP6i4Ye2O5%w3i?~aJ*L=i321ydcqkulXBgt@EaB66SOKlbThs{&-'
        'mY8xF7?r!TfAXafKAzTGJR3-DiRq72aVz`+6#~$n6u&sAF=A%0(ea}5>o{$29g*f&G+v8%85>nO->YRG`!6MtOhXZgD_QS&'
        '?%+w~GB53wf`VROE)TdHub!Tcq-n)bw<0d|D7FiQO-W#VNZ!T5uyD>{-wka1;Bo<$tm?NCILSz()ITWREzBw>h$hYki*iAL'
        'O8@^(*^l^f*+-dQ^>|6jq+Ufz!<P;^NZ3P?;1IKmDz>GG6b(4f_P0;wo*@NbiQIo21BkHyj57L|h(aNV1~71BOrbZ5R#={?'
        'M}!$}|M9PI>^^%RnRf^Ci(Ou90Lvz8wjn2Yvnn{MghG2-W0mREx7X{eggf5Y!3${|CWrYm5hVh&d2|AD<;7j9%ZNcqV<|8v'
        '^Uk>gzjlOB+15fgj1T@*ssWK)tZ_m?H??-rJDB}q*vMF=<CP#CJpWNtmOV4IT&2K^&)*vXbgxy?9;1Coax{Ci<;SBrBot7='
        'Ku;nuKnG9h87zknr58OKP6kmaVNg)fw)~Tpz%Qq8%)4T8K4Jc~PjD7ZUME!sQel5fTK|p+2=h(pgO1%!4-v41pyV*>Bz~#}'
        ';Nh+ulPBwrfPzL>hd(3_jn9*scUHqP8pprKC}9IBxe5D1(fX2nsB+l^63s*G*n`7agV`XHvxzJl8WjXY9e%_eD&94xsXp)3'
        ';$jyiu5=Mr_-Aqfa2m!lJ%`S_6=h^qn=K?SGpiGzgX?_8BM@h;Fed<aYfi%u#S3*^$U@sCNbLZ`q5V0flgj6;hN1w;vD7Of'
        'P1X8fJoTYc63(oMN;A3Sk47c_C`oGXJPBv%lUm725!Y9;H;<=}LCi=_CSg7J0jee@wJFu(D1z2rnwf$s=oCNK;~(k>OHWR!'
        'ZnFxfH7T@JEKC-x(c+-hEhDcwOUqYT+88Ls#p^Kkix$?Ab~J}_$kZPG%>D3k?Fc+cO}NZPTM3OQ)q9_#(>^6B?f!_77xS=E'
        '6c4vX4+8TsOIoBJYgiN4H89UZcNQ&5EnuI8d&I%15*PCQlZX?TpNOq{=h7dt4PVMIaKlpk!>I2wp$+V{tSK;uls?#oqxlJz'
        'zE(aNI~i9%hV~jdHao&=YQq|Jmk6Z_ol|VDEU!SAO94_>XH4K4PTGJ$TQ#r>d&P2Tg;ISWbAC@@*;d#xQJlJ8h3aU*k6{o8'
        'e1A-sTEUxgE9KG?5@^*(NSZ8?Nwi94CMq~8fNDgWPp$I2BKT3?<P<RakQ<*_Wo${G6#4cMbYGNm=JCSWk8p-YI~Cn3x$7<*'
        'h`LuR5r+r!-vUVCHEtM<FdV_WplA%LfQ5GUReceM3x~*2&1#{B;1u30GIjG&89V2`0u)TpPJ5&?JGtARJ*v}%%ytP54W&X;'
        ';Tntm&d^CBr>_Tu&`m%_k$gr-oI{;hSBMKifXF^i9Skz<L%Izr5xtB+7}@4ly73OpvU8n@#4|^q5A06@k9R+eyx;$<Q6Tdw'
        'Gm7)AR&21DP_5;X(>Kv{sj?yA8c@9@If)py2l3SgrDrTcjI{x6fZYfnqDx9&OSneo%q<%<ni`ImDI{zbSQ})>_a=2UN-W2J'
        '677R+IS<zW(n~1U5j=<UIa@p9QUaczM+jOA`sjT~l*6K|M#{-aobOT62_PM=uZFCwi}F-D)lx*(cga2mEAWCxl#jCbLXnHU'
        ')PjJ$k7|0ENb3l~F9HWzYF3^BYt;BM>JV;O0v8KSJ)aq0@F(ZUbu=syOYeSu5Nc{is~(uS^tfc(SFLsS$Y!(2iU=xfJiAN<'
        '%_^W3bGFqf{QvL&ve$8!!e3c6wYhTIyu0NS6xvDZ(J1smbtbBhQ)-2pk*ugU(J%LFd}vTP+fE#3Ap)aiHg#Hmsca>t+F@*!'
        'V+tviW_X-xSbxj(W)mw+vRGE0YfNw6V54?LDb$yYO`K{iVvJY&t2ALG3wD^ZKrbZoY&Lw0G!<5WL%|#Y{z~?$J=&&2vRgk^'
        'O5VylrX-p~%^qymjIaNr*b^C!LAA5tPtlhf210ZM<ZvbJA4mzv{UK9_B?|Zqo!0Egi(1vp&q%R51Z6L(R#vM1D(97%WCMIf'
        'i}4E5MJX7GkB~Z__-*OZWQMbi_<Q1+Lp^(&mo4STARWjPi=X`_<GJ|%=gK~UNenpm_Upo;sOfsv=Mzj4NI5K^>vo~F<e4Z@'
        ')Kr6!m5A74B^hf@d}RilH+~9AbI{o;?i2RL=-E9H4pFR>Nlvxc|MVluy6_5b=QmAiqc-<y1rdx=s9_R4$}gGJUuJ$Y)s&i<'
        'V?7_P<LUAm*c*$4Rcl((2+8+Mw!29CfI>IRdsH5~+^Ydy`F6T_0dm?MFE0%ivh@~7N^b3X;q>|0Z9p*~2#@@7>amqZ<N1*a'
        'hY~MlYXoxoS0XK=juHi0L8Z&gT?+icN_}nz8r@pW_W7SL2_t?<tfHRKL#I-Z=5FmTlmuWViStL~BI3?odzgP4O2iV6;+jJW'
        'N`Rq^r<nBd;EC+9J9u27B*BIlAp4a2>F#zX#9#T}ON0er3~)nmNI8ox9_i$8mB4Y7;#T$W(Dw*o#igt%<W0!MD2o8fc7$M2'
        'se?)OlYbS)9rM0sY%|(S1I?r1l8u6T-83CX)4#^vA4HFFj_PaoRsku2%?-4Xru6<LOfttm<`1!>Ih`KsUGo%47=qFWzr18I'
        '*pm6wT#qje2wTvmk={Z%-kEgH|A^6gzm_8g#gRH3Q5wogR%`78n3Kw>HT}EBqefelV6Z6${WFBN+8jA=%$yGGa8{7(VAK_F'
        'C2^EQaW?(P?3A+Df&Gd;_<{OKv%2gdgzA$m5;0cN%vn3$4X)9)Kw%;<-<#bo<^!)9@2(26eZp@C3>&!z+Jb;s1re$jhyMP!'
        'Z;V;CxBqGB5DvYfL{|$3K3fyRTF76D!`+&eh^-2SrJa7!Lvyq<L=D5<-%O!wOhG?4q(z3J^y@jknS+y{HXk%-sU~n-BZ1b('
        'X`{Zla!d^Cytn}0lV*ERr2h1OpH?g+lCTh2-nJ*{V}9pP6LTt~CAiRNo~3FFSlRnR4tu9gz%O<^nu?VHvjssdX-zMu&YwPE'
        '#hu+_`GdBM?%1<b03d}NC&5eGm8CJAhvdfHp0PyhQvGQg%_tZWR>y`_ME0erA;XN+<2WQ&2K@HwLC(Jzlrs24^@F8=8PqnV'
        'U#LV>ismUnOdIRlM<V=3Tqn{7zeM_4V0D1^7HyG{Y0RvqDNc_p)`d(Zet~o}q>5CM;JP?!rXY2tuNT$E7M;Bb-g#RG{T7`M'
        's_D4EM`bTIp=_igrG%!kANI*J$>x{J6$19Q0!iig{eHY3wx?eBrZ*K=xB}t}ODm>nKH9A&$i+-4XTR0L%Z2`j<}Ymt+hRgY'
        'N+mvCEl(@PxwU@Qm8bvJ;skY~%9O_C6NSOj(l%5x->7%-pCCZQOOfIZ(s>H+J!}vAo}HWK!2TGJZ|#C*DVLn!#449t>80Qy'
        'PVY`3G$?_2fWe<uN<Z^kW><<*_uhRQ%NXfeo5cMH6<&3udl7<V_d20sx7qkXpW!aKQ@rcG+rPp;a>fGATO9cy19Y%=m!WLH'
        'JBf+AeZ+YDLQDvHtc8&TXJU%CQ=#%&B`)}_a!;A^$<8Oy-DS24Lm^=2?mS`@5hT+#;~c^nvYD{%su)@Kump@<)-{3tn6Dvm'
        'MJrfAQVMgSo^UxAvmKQYY+BiZJ3S@VOKG2rZ3%@_-&^&LQ|oX6Udp-Z%;IQP>n3mejR(Kk;6Ky^BDue$VyB>lDRzi#SUN^S'
        'I{KE50U)uT(Q5Yzqr%JIWj6f6oji^K2O=juv~Cd$_`_6%%Ak^@QRGyjd#y(F<SC=+L=HHl>YtA_bCNkPbrVyar|l}JMBBc;'
        '@n{A(9fZr(s}S07c?swM0h6$l%hFYS>9oLYCI0dFMaW{%ZQ)BO`F<#q67Qc76My=V|K-=YX8ZmdNJUD<QFvoQK>rq1&m?cI'
        'yw#y2p4%7m*<3XYPsy15ND+&`VjHHJk+=N`<&!0ZA!$fKCqF|NnxK@l<mH^h>$pSIRy1(Z?5DjK#<@-8K^8Ez?&cH=2YZKO'
        'I@h2FSp(2;>{w;4vCG~|pqzyF0pv;rUvg-YGR>I#m@T`Q1mH;qN3a^3elQN5A}6qC0c+lz%m$TK{L&O{3HB0`jxcC+W*>BA'
        '1{~$nCp|BvPZ&2ZLMyDsG5g-#qNc2P>YSwsw`9;}J4mK9D^ukd1vX6Bqep24M+QgQt2Btciv_UmViT7A${)W9%8xNT6xn(5'
        'o(Z(bmXZ>&N*jGpDutAk(_FJuPf{q>ILOFvzw(4N4*Mi*L-u5T9{Tm6LUVzt4DQe8Lfbp2wYYgxf0&VeUMdX2nI`9NCh}v#'
        'mTgdP4>}S9Gji6nhK2EJ#!l55)J@rF3*{ntbF{y33ulKEGs#fVG)~~&O1%~=jms)y7K}JG70dMSGmNT7$67UWW0>Kx9KW*P'
        '@mlM#V#{gGnpd?94_AJw6lNb~u3curkkP?GbSWpC=;Pm6@DK2<R7i+*QMaG!<ut7bD_&^XKZ1{)Mi+n!O>Yj&pbWhHat@i+'
        '<ys56@b*{g+_+S|I40spPJg6}?&D#nMf%{5GI*XYFj)cAS^(0<GBT5>_a%lD`hT0Pn#Yt23UH6=hPC!1LC%lEWeXtW#k{b7'
        'ANh%)MSJK4mnHMn^pUZz-I9Rv0J+2cXDK<##@&$v;r%jy0|MO?6JqXsZO(Has+mbZ(zy$iCWKenxc78A2saoMdI>W7vx}+G'
        'Y;Z4F-_;7iXWa+hl59O-jV3W*PP*^)`&*&d$A_aYK&`3p7e$pa5vrZd(x_9DeJvb<#J?DQ+j5ui#35mjdx8zLLv_Ag&%4>J'
        'eTL^FSyaiVmbYY;jCdwBJ~`E|Lfmi*-B~9RGx8D1L~)hzgqkXZ3wP7uk^f7a-lw_(U}lrO3dqHw3_kjwF~3Z#Z3q!!B#Blx'
        'DND%d#VE>yTxgua6$Vy%8SqVzRIQ;dOyvOk;#eV%ca?Q_d|oA4MO;)AN5xwnCv%_4kTB%l11!k>%6>Uo_98g}klDFF<d~N%'
        'S<3@rt5*W(ItTFKYFCw)Pw8b0QqG-zTbLL{=Wf*sWd?)SdP+PU!cH2y#Fy~5Pg#s-+nK8MKBNwyZZepIQT6aqopE)78lrAS'
        '5b}r=PAyrxtHuweoPdi)lnEEWC6a=QpH0sURyVqjI{<G#Y@kd;CJbksf`9Y6&r>|m&svnhoGJFSYKpXe@8l3D^U_a=l_>|Z'
        '9duOlE7_Sgs0213uRM3{VG0@}mlr^`q%dkdL6^Ist{kp&<Ael#ysAuqIoKbMM`f3*dLf6Rtq)vEtG-5_Gdthli=J)drMyYd'
        'qR1}Io~?IoYDq-fG}q21|8h1sti}t)N0V-=v{|w{H%qM{3ia{yrt%0y*p0VpRIA#GwF?lbxhy}$GiB~vRWQgW`mXp_e#OMb'
        '${Cf3kHg#pn7oBj|8Uwcg*Av>!l#AVRn8vBeeQJwL<fl`)_Qtt7B8(>0>Wc^4&afJOGiDgcX8qys}VJ#9!5jA>iiiHkQr)='
        'RM(R)1Z)V{?}axZklglZ?P;z0!H0br@|@F6v{ELcRI-%8TwqADnOr^?l4BE=4#b=~vz<`8Lsz}R(2&ZS)EAn`%xEDkow$Y4'
        'N9dKLx)953H?EdvPv^1m-$1yL^4FxtTu2`4tR+pBATOjGMCbufBCDQ8PH(gejH+}$+(Egk6Bqry#7$p!6`z`3an6F)@n!`v'
        'f93sth}$I8W8Xy~VFt5w`dXjNN+muM*jWecLn4F{7+V6_QEIv1r9AyUit?J`uh#!zp0ygvnIpnJyfwt(gTpumRGH5zl%kp%'
        'V}*1*lQ&9F3$g2lzr6`h(6b$dSd|gvpxH*#d&E`2u>Hb<zqcj3jl1wZ;t#V?OoFe5p41M=P7*7<%;SO1PQc`EP8f@~f<A3Z'
        'x7aLlnu=2*4PJ>&LZ5NPyTnOl^PN+t4-FIUMe`;$ZH^^haRPYq2PX^$57Mn|D&os0PWvL%9t^UsoaB+xF(?p_^7Z+JCh_7<'
        '2?0$Qkk~Xt>4c7k`~IUf3RXQZ70oWw=3p9F*0vT!8It+ekXF7!;Nz~ZE~9oMvL~F}e(|^o(CjeU&k_cS{Kbkl(R9!zO);F4'
        '&ao)7GXru>La-cu?%MyvW5$ejNm{4iMPG~k0*J$zlY49~Qx%W#oHTQ;@&xv>5VBHs8Z}*-DWvYDqMpx>tF8Ftau*)2#>m8{'
        '7)t;S7e9z9>$5d3)S@pu-Z(EoeZUbxez$Q}xekv7Pz<LE+lZ`Cr*Sfw)GW>cP(ZB`6@sD7J5@;=g>p&n$;>|iSN6{Km2a7-'
        'xdd7fBP2b>6+Tx`f@W%dNJS2Xq98UMhahFdR3pC&62uI~&)?ar@|z6D0a~`wW&bN;A%H{t#?uj=sJ%yJWR2=uk1_-G)gCLp'
        'y4{Cs)I@ERXi&)2-SG|=_kk&zjfU|6@^?R*U(I#PUW>jC_X63?5PxdXP@*-OINKhpxx>i=_C`H<wOE=rTVA^2!cfPDt>>ls'
        '#)(^upLXfN+a*7Q2tya5bQZdUWj_h=5JD8jGEr+)h~q4n;-B;PDBiNzjRly+zjXyj&dki5`4J?$fdnM}H_G33QuUSY?Odx<'
        'h7Hlh7SPK0phR~j`rzWK`VUgMMPX|%jZm_`dNEzA#~6@O^Q)0+R>f60ixaXedW5FQ@>!l>aWN^UNa&iyD+LsZ?n$K(zg!YH'
        'qeVRKLk{B|XH*;Y7<Sb`q@2;6i1r$cv?=*hsfJTSEEVSM$4Em~7FKl?bgu1j)JCDd+vnY&`C8Mda)I9z-i0@gMExaIMmTL8'
        'L3k#pIzSx*MV4>kLs9xwhM!o%SI!fxa4H6k0ye<unMwiU$ge6oh{<M&8WzO<mPxoJQtllkNbeNy5-)f^hIm#*x|~^(Zbyt*'
        'S|P6zJE4sN%y*HQ{@~@_5#sYC#i2v6RH8{RC5zXJcHrl0i&nEc3#Y3g*{)N2mInuNLrAS6j$f0+j>5ID1lu@)jx<ReR4eLW'
        '9Tj+S70|*T=tWg>_ow~AnZdI?bkHeNx>Kj?8~8^)FL1nzGnUlk6z=RkTu(My59?$U{73dMm{|dIBDK`}beMu^M+>|_(K5(a'
        'zzP~|1(JNqvhuE6LLIH$ef)_$AxU3U8+gp7?i8@j?+pee-D#tzO+PfY$zT3&z-KTk|FDNPGJ@cxAwrADe)k;{2rd7F_CR-P'
        'tl)2>Ws5aKc)Pd`4UjM|A!S<rroq4+N^wMO`v?856>YB~u^qX41h`H)REfEYcs`p+^s*W-&6SysH@ja#DN8C%62LL3wg8)&'
        ')1sumUo;1Fx^AJ!T_oE`MQ$o|${PcN!5NS6QR!Dq&Ux7`kXNl7P_kg$_D3$mB`r%U2=LK<5x}i9asJ`LheVnd1Spo7oBX_N'
        'G%;WJYJkmrLk=9Bvn}2R4dHTKT<ARApa1^ZY&}rI{QlP;JfRo5(naFRMJ?Jb4xL^rwAZ4iBVSiY;%^5e3-jq-#863zD6!>O'
        'Ws?aCGj0dmk`^cS=(`6yc=WQH){><|G{BnInNdowCC(lN(SUj`As1rtjl0D8i_vJ!obrzTcREZo?gx9IRF}bR&O@)EvHw9c'
        '6gWVN*+BL3P15IlB%g!L&TzV3SR;Mg+A%Kx8Wl!twsdG`W0aVJNTs|?4ZGjUTZlA*VTZIiKy+Od&6+|zt0a9DCyOVbr3d$z'
        'e8|qBveC9}w2h8e3MNZotV(svg1;_<mT~}of0-ANtLR^uUuk?SX@3w}fDD(Z2Bs_RGd$WilCmJg4AvD+H8Jnx>Fnau-ht{a'
        'Sfx5KeSDSXkIy>AWGSY@mg%&Y`l-q-tzCOZz`>pJ&I|0Oob;yJG^dcJ7Hv8b0G%@-LbvF!g0w#u&Lxg+sTyN6bg^?6W$%nw'
        'y?8iW#KPT?Yl5U{UD0k;Xyp_|@F=QQ`5S7#obfFq8gi#DtK_YbE)zXg4BkCxT1%ylEqYEnQyQkF8<uhbrx{A}sS94DrqVt0'
        'a=Gx!^px;f5S@g8?((uMW8oeTf2vGP?r67*3n2f@?0F-|m#iJ7mX72+(A&u+_VRz|w0b}O&mBd6Sk7Vc8q{U^p+Ohax~M|<'
        'j5LiIa?1}3L9chnkt%peF|CCN%SXiuu!BO?t8rFJ6`IAN!pMQ|y=eZH7FE!bf+8u|scI}Ra{gQu1ckFLk{yYSjC0Aty5u~w'
        'l3Aq4twBf;S<o0F9M~^7cGjOZer=b*S$;3=MK%E>_JU<6N~%TcrLrfFrH~w_mDFE*hVG}@`|>ayn$+a%y%2p~^k#n=6DBk9'
        'Vh;;1*SHAAt2;G1@l{*a-xG+0dFPz|5R6G8@yFFw=(^6iwyXDDEfc6gG>+z9T_|kjI5E4vHrhcI$Xo%|TRJTxN-n-bj>}Un'
        '3w&DUO0$ahV0R{}LwHxHbULpLS(Rq#-Pr?$VEV!nNN=K=`DN~2@;t(Q3cB*1U-<jnYp)06ijA{M8JRANs7mT+3|(wOt5Exm'
        'sh9-}$Ayv9YC{PunQ0Bvn>F#;A`8|g8to}_2)%ls@|z9y1^iWdkUbh4{)o5@xeU?ReK&I+0@4G*v=sTNe78UW?Yk7MA3*qX'
        'd6AW89-}6qjftW=KJ<8aCB;WbG#zIfJZP^P3d5^cBB(6O;e3N;EJj{r?zRxP(A+N}fS(kB(=lT@ET?<t&`qMh!Xi1(B_2os'
        'k8BDx`7@)!2<WP&f0V;HE!Gj2mp{UA+4?OKughO5g%qmc;VXm5<Q&OIU&ksr9{2aC#6|UGMuYc)D*X}Xn~GcrxaosJ_@Z2e'
        '7zy?x?w@D$Y#ZWDp%Glb8)DQ2R4<Y_{&UhGwEUPFU5?~X5^XYkWx3J=L9s23i3HqoIe%F#5QicA;?$m6LQ00DLjaL5r8dzt'
        'M=`Chf__rv*DKZy7O&k-b#JYBY4HGodZ8J!%TkMa9GT>hv_LaxTA#EvFLlzA1-4r|R02Vx%<cPY=-WsrHvb-GAuppUidYhi'
        '3IxufIqR#OmWnDmE6Ztl!aYA~dBVMb@*myy{Dc){l9Mqn4Mq`jkZrrd*BW1gB9nign7Q+uNmpANO*_ccdKSHg8io1+Nqe&y'
        'R5E{1-Yot%fmLeJX`tanHRFMgcPEfWg`HWVB^M8mTv3+<{57HyVl~^CMegQNAl04u1^5*W=!gOu?0c32XmmNi^*?p3835P_'
        'TIut#81@c(VR>}e89F1gtltk5eG-k44R&dWl^kj5H`J4p&LDo~C1_{~2CyM5v~YmAa4!U~+~asj-cY8uJxfOo`zdT^jiaG#'
        'beW0MUZ^2$H3Uj%eZ_h*C&~+>JlSj%-`To5K^#&m{um|Kw^ynGsy5q}hq6brJ#=Ev(j1ZfFDR2nSiD3E#En>8Ud;*(m73fi'
        '5(23JNCvg9`Q-;!$g(I-Ihqy_H3}JNX>7Mynp!nLkXeRHpwDHoU0Py73>Em*TqEkHTnqkyDF@I|ub`F5gz)$m`>49_FhXs*'
        'cgs+c2ZfF=TLvqp#G9^w?HAFPh|}U-s|hUJ!x&$LyOIgg>&Uw*!_aAM+q)UnJEjQ<#YWlv`^gH17YO})tTfw;{JvTj)>d3K'
        'jRW#q<~YbOG+>?}iI-iumj+w`Y75aN>`IP;r&<A|nhshz`5*9BkE&y$=_#DLfQv3Z{@nEANnk8PDhu$MadoHt950W1+drf2'
        'tjBz0wNnP6Ou<_}_wj<(uswt6efMX%KXk$^rt-je4(f{eBwxcH%0R+SvYwsgYch9?BH0lLjlS<c<=2@ro$Mqo1C<L4=`A5}'
        '16~SlT4kM=>HDXQXC*&6%u5%nDlQ&W3)+iVT^GkS1oZ9l3wf{diL9Y@8nIpL5Z+Pp&Zw*M-~YV>>*Z8JQx_99ugUT}tDr_T'
        'U}2WyC0+N3Q^$F#m8op)DY0nOtn5=QtN7-Uy+PmPqM<?@O&m%?cs<^Z^I76#$))nz9%aJ~lL6{h6=b0H!}e8o<HdmWa`s}!'
        'H0(>%u7sN(;GeEXhMlE4RBD%MhpU_GZN*68MKoiAWhPd_RxXqNfb86{C#MptbHt+YgAx(NxZx9;QFt;dM-A7RvR4`L4Qg5E'
        'DpXCV)UWyv8M!vkZY9`OuZB<Xhewv3@@TpL^pDz*A=TZ7^NW1<Q;i$d57dSMNV~?l1h3@g3Z0!(KGrnky1(EM#3dvHAO}|a'
        '8pK5+%N~mqFY+F}-OIy~aHs}yPCy=cFXc8rx;GH8BTyfmz0bWUPueEQQk$hLZ_q@Z4<5c80}2OqE_;EEgFfpcDvDwLLr5se'
        'B#~ni>ELEvx%o(02>{nE5vmDWqFJ-QD-VV{RsG4Yr6^h|gflQp1z-_j?ZplrN0fcvW!^ob0N)uc?l?s&IimBI^f)GQtZV!h'
        'yXr0<n7;Apv0XrhSeD**;&hsYL_MV;O(g3*I&gZ=lJ?3UnMCLACGl!F6ZHg+9E14euMT_6dtEr~oem|rxkKQN8r+cF8fc8*'
        'Kzg%7Q+hU}xiGoyaia)Z_DD56#tJ0`SuKTPnBrAK^41<<MG>@7bf1<4hI}Sr;3BJKM7B43eu|ag1<%oJRzAJ*DviRPw*Jg4'
        '#Aiegabi49Tvcqa0^2nKA=<Zr5Nn7@3y;_8`G2r4T0vEmp-~po0Y%-yafEmD%;V#*%ysqjv_S$`P+jP5doAc1DacOg6Blgo'
        '#oX`F{}Oozr{2Zox@?sx$1H?CkB1V+7)7dmj4SL(>${0ai4q_V@$z3by=>@H9mlgL^mo<S9mRs50Gat)J?ce?u5fu82M?mf'
        ';Em++k`JY=Eq<WlEOiOzoU_IB@qwppbjve3(}<rEvzx%e&r`bHI;jk-_G7~AMGNN)@ogg!Uqvtu=$yBR@A#i@8I`Ims{^y$'
        'IJchc)#T~-V!`H*Qcer8W;8DAhl?=xZ45}=+{TGY<k}#hZvmhTe|BlE?@){DVx_Q@E#%=x4I;!qw*p^tV-Qk&GMJ>`k<+tx'
        '?e(Mr94K9#2ch8&>Y-EIN7=ELsTz15g9I8S<-n0|ir$dAv!>U8XUx*f3mShPsMadK^3+X->jpkxv@>ja?p^*EzIT~nv>-Kd'
        'J>}zA7?t*@+eMws659oYEdNhQ%aS7(opv8-(JT=h2p>#>&NT=hC_jeH1gxfhkS`Zv%2BDMZdlu?6_s20)L~M=;fDw{S4p1Y'
        'aLGeu;Y3{Xqb$gkC@+>)37`0pX&`-=WPwD>d#e1!;jpx<Lcv>w4ySet>0mrUDE;(HqXKGgeje_&GelPs7U;7s6UJGR^iG4w'
        'q(*|$1+SMV(kBJ7?HiXrNMlc(z_m;KkQehPoWaXsTbn-btUR4EeMH+&P3Ri;=IBe^+bAZjYl-!`|KMj}C#=utl3jwR2Rr8E'
        '#(7t}X2{Ng()5LitM*H^NHmj}CJ#?Ec%n5ZwasR)VJ|7Yr@J8%3q<u4vA<U833h^4%U%P*Hgv8`@#UG^CRpt(LQh*VDyzY)'
        'uC5`jMv{y%L*yB<<TB!DU4pk>iZoMtT&pa$y(KE|V)0Wx-E8rvT{X74Bs)O&K<99A>V9f<g<J?G_G%jRrilWB?ZR4<bL}%d'
        's(F?aedZn?fwu38TRzoRASkOIvJs_ZXZi!w1Ee$Ov}B<9H?E|lpF=i$kP{r<;+J$)a8ZV%oMz=kluU88S)+`jRWMEUTc870'
        'Bc2>-Z!o&^D&8*0NC3~WBv~x@aLKkzm*5|@?yK;Vwm7P%QkDudxIcw^H@ck{3B=1LV3jTsXY#Au&O;4kIpgMz51^r1885La'
        'sfj7^Svt>7BqSuu`XpNXr<2TD?Y2JjW8LEDCF=M-56a`)m6IXBPkIA|(13ZEIQQMsaWLBD>doV?OwxH47hn+1$Zx(Ge(hzC'
        'E;V~2OPKP-w#yT>uq7@aZqUDaQx|whW~>BDY_w@vUheB*R&mbm3>MC@^Zc}v;K7`Ji1J85GJ4Wr)xN`8sncZB;c}sM<Pg;i'
        '0|G0zaiW??V8n2cYBaM_LFxGeLwLNa*E9p(|75lHvi?T4x^nD@jOI*@1MwQvcQvYSJ3tbLl{*l3ndz;U(-)Pg*Q+tkhcnEb'
        'hz%riOuN#0l`6sWuz47a5UJ)ysggWm&LqWEorzaoJ?0-osn_f{#v|4lW%=QI)_=`BE18^KL#$*%2{2Qk$-%zLd<%aqY7{t!'
        '&}X2$%hr|$x5<HKWzd&tb|T4IM{N<%C|y=~4uSnevGTGn=!%W}=GW8XfJID0%Qe<&T6ooAz6(!Ogyf6MU>3A*h&=Bt$5<y&'
        '6cuiueMXPg)`1E53OHu_HB4*E*lf*z%)0>*#d&h_ndMDcZd;=q1d*p(`^&j`>0~1_y>oQGB%|a#S6D8e5#D`<9B>Q<4Fz)b'
        'QI9rcK8!5~8aXvvAyAC#IPd~x-*`_w*7gx-a=P5?)%fkWkmp}$CdNl{dJ4_sfC+*jcnBrTDFh(B#h=jfC@EqT4WA`ww(R6g'
        'LJI-6=z{u`e(ko$-9z@Xd$B`u*8$M}dJ!U8j}3?`-%ZF|Mq8tE)#Prb`nAN3mQ%A5QX(;xlJ%5;E}U9or42_^3+;av#h^&P'
        'PVmuZm9X~`lRKXtV5b-nBi8}wgq@anQ6wVMX&SfqtS&N@TWFaPTZ?;2mC7Hqb)I+^rYP-8egE=>L}u92&{b-He)GnX%?|4('
        'escnjxqDnwGO}KDb;@{o%PFcwR|D~lQ_MN6uvMMl?TvO}7^CU${kxwiwPpeo3z5MJN!$z&T2cEteYAt-JbXY)xcV2F@X+xK'
        '8Mg%HqrZ$ISgeo6ThfY9GW+DoT++n3_AeK)Qw;`oLlX$YzQT+e=ERq^edC6rjbKErXjq&zPk0o>(n}m_Jp-skL+$nLM-t-A'
        'i0s@Zb2vry+%%s!QWD@o_e?Bfm;Zu`jYQ@_rxZBNqg&(TG9+^*Q@u?+g*MKUfYKKieH2f_?a`$0k~*v|2&4a`q8fy>q8irz'
        'W$Q^Kp%s-ur0nfYED(rbJhEKXEDtJtKxM(Au4YAx|7uns&$Rr~&jo>{LTf#D`SngHTM%>vwy#Dg4wLl&MyfeK3z5rD#VpX&'
        '9-IW?K<iI}d_$xNFFMn|w3|yzPjf-oYfol{=(+{nu;V@HdE~|7jCS5+-HJo*4PasI+R%cPXQ{U|cFU-hHH4DW)$Og-6PX#`'
        '1`PPE54^U}r@d4YkMYMTpp)Q+Q0>U{YcW5c1+a*ih2`a@@v6|5ZLiP(Ne0DnMDPb`WX$UcMLa|;Hm5Jz^jpnO3Exla2RFXJ'
        'M$q+z_p|rAG1ip|L_wjnHAuo`!`h4WRJQiJQkq@EcgeIpg0C&H5z@sNrH;l@NJ<p&;~~uMpYqETr)*Kb0JBrOW>{r%HIUuq'
        'u3ap;=1}%Vr2JPr3_8^oPNl?nCW9i%N)-^g;2LwW1Q7hjza$b08XjfIm%;-aFNd`KbHyZ<nn|5}E5oe3K&p8`x^8ASRxaJU'
        'mB{93^Sx<zKwWPtCg>plaJkn9LQ%`7c&J`5BKD^mh>A%i4h$L1Lp4VNVytxwW8WlhLCJ>~15TJ)6q~Js!ZDRSc1@)T*`nq8'
        '?Pj;YOl}c9J4<r~oP#?;P7V69SHz+%7ssnWs)OWq#%`|y=}v&)zvpD6G<2|JRENm|ljCe0pt}I~PI@E}IMA)4G(OIz(Cg8J'
        'r}Vjd&;U0eS9&C`$nyJ{<k(eqFRL8PL7)hTkTzhTAqh=3fOF<wc94^T`iE9P=3fqhBnaWb{E&T<ivK}NkWt3)Qf0FzuBuXj'
        'q~o9!Pf=TGOF!Q-bi^87#5Km%er0NKoBuQbCD!9-6iz?3J2+nKJ+AT|7bwr<rPokj=)_UOy;3rJK+t>;roAuAEEc!IU{#T`'
        '1o9NBa00))1lzNMNdqTR<dsMjne@NeMp{(r%1p@?q=HBxpcSQkl-mG9z-Q+6fmnj^*a_LA^9a5iAk=DLOrXOgC+RIiUjjNG'
        'Qkj)_f-r4m#R&q9glXv!bJ6@DXlWxoAFC4J#~=PUk>n>$6e7xXnX@<S1X4+n9Tk}l%1E<CLlkWn;VMkGSW3oxV<X%vKaJt`'
        '7-f&Lun2=vyi4d28J-zW(nr%wEkJ2w6dnSzggk&;{R=p|QxJe0-h-Cl#&f?f<7JQ8oah)xeDJKdxT;YIe}`eGbjqb*QD;oy'
        'WVJlykRW;i!uRX>n>kuI>Pj<yE-_V?pr2%$g;4qe5aH!!UBMQlN@|`jLEWU_xz-~xVu9dZPZKM#2$9>ls2-YqQhe2%o-d+~'
        'moq)Y{~$O5?A9bXmH?r25=JPy5{E~l$2Awn4>cYge@hO~hn$Aa3_3@}RT6G>Ki=t$m$GbU%Jwwlp-c3oQ6X0|wyK?4`|KIe'
        '@V5*sbBtfGWT}13l<*P-Axb=-x>m19v5NuBvUIz1jr?$<o=Rp+I6-yF+$rf$V%gS4?~J818{3#r;lDrpdmO^!*!N@(04e-~'
        'EQqag?@<L9Nls;=klqQN@hrXckOQhLJwBu9*9mqK6TpSheN)7nOEUN9%H(8EC6o?bLX@KPR~eP0oTzn;Zfty0MnsyJEaa_l'
        'i8{gD{LvCZ_Bvnk?<qU>eYr?=JdI}A(#e$}glt)DjjC3ni(ZS9JU{A+Nv65Cr&%vD9K^KR84r6RrG6&7ewx-&%@^fG@a#mV'
        '8frqIQ(RE}#Kxdm5*P=w-v7PH)^Rj3@>BLMfEBQ0#JGUKc?~bXJL-G9&tpGCh&Yv4G2m-N5gXFQ1t#+#6Q}L%tU%>NbRHo1'
        'W!<tv=sh6>4NTQRvpZgb`XwcxKENc~8#nl=8eqv~AvD=S#**=1?X_GEM9>z^2bO^I@q1;|wck>qU*NP6&7Kt`;yDaoIjn^('
        '4LXcq(?_VcxO4)+fLxktiyI{;okT1hRT*Ar!0=+<%u?^;irgL9@7GuSd)Q-h!*EI+3}%QZbVsfVvmHS`dwGgFrYf*Q@>8T!'
        'WB|?K9Fz>!T=C`XYl`5(Q*W2DU5&%Z`BCQuJ<GJ;LR%+upS80iHxJ}nnI>Z*R=|QfUoE>I=!@px*n<9DL@-0-=)UTUf-iLb'
        'V-pXEG)i$d|Bdwx$t@_jrPFz*@fj#`*2~9zDHv1Tq~!p-Y7mz<p?Hh36~RU;`rUtsJPm3c&|e6n8K(_2Pp=Kai8XX?lShwJ'
        '`fRS@pEqB4jzng)Wwv16JZC2|L7J&o6I=(?JHBl?8?sUSw6Xk=DOG<es<E>kr!E+3OUX&1G<c>H8YA+;CT3RYCH_`7z^SGI'
        '=)sQ_h+C%eB`iDyVHfzjz`k@U7Dz7&m0me|p&h4p+vs;ZYmg=$_Izd8*Ofn8xkpg<Xo@+72|?hwb21^BPm2d4J6bHzYsM(g'
        'EMcP5A3k61#fyq7R<2#y-`f)IuEgG{<5#Zfl2sAN9IE}~mMzgIU4gPHMXHQuQvBNA6md0?<dj+#L2wn8RD*IyRi9|)0h$gK'
        'YP$3|`3YiEENc2yZ&l<SZ~rlL$CjXSHAzd&<2Y@9Xr;H(YJ?1clnBG}IkTu~Y{a9GvopogZiUJ{<|u{{0^lqRNcn7z>R>n>'
        '22DU#Yw07Y><OJJK!j}OxZ{_mFxhwDetRidG3}ULJF4L45EPfDW+F8uPrGI}Irb9u7wFq5-kdc4w-tynaro|k`6Q1kyoOFo'
        'dkmKd$Y(>(pnAkU-?a8_#nWSV#)>fN4=csh@+e`A>cvr(2B8i8w+WU<vxTc=q6T<D2=0^b>hImNI(v|;P6_9-U8j!va+&oI'
        '-1i{M3Pt8UN}*%y9=&{Ml1ZvrUjF-QUB%;OBBr?eqtpvN^OmR=S)y#Zr9Qk0r_4iA0~_xuY64iE5LhPV@Nk;We?r1a!-X(='
        '1R25~(G2Y@MwP1=LDhMZ*<a~7S@WCQ1nvCZoBt9xIT2y;2FAxp%qJ?%VOKy+>I``Cz~hK3cwnBc<aSE&!Du=;su=+W_*I=M'
        '@5~!hsynO7tb9C=CTw;$-Bqq(Tv;p|NH~q~vOM<k6y&0Oa}==;S17PyMI1A^m=xLeGo?x=r!<9{OGqSvWeY4=emtDuu5nRh'
        'NLo{^Yl3Ya(X?JF(A^Jub;o{{XqpRjjAHdLxaPbWn#XwP`5Ih|qJkbqX@kcjAxvB0no`V?ls2Wsy#II+@8H&5WptVq&*~o`'
        '$;=>cOm)aiF0Ulmyo&UxzI;MqkZ1A<ZS4A4qsJi|L775LVDEN#&5h(8mXBbz%7OaQJ4y|jGVD?v;GP41hIu}TNNkFYGD~YH'
        'T%`gHGEu`r+rQ}@;;=o`Xr?wVh^L|X<r-0hC@^b07NM7mIz3bKhSOa5$ROvN(RSM;*jq|;4q0i!b_cz<T`rL}zbtLq5j7fz'
        'wGt$&yLsF&jzaKq5fx^kvWq=QvZPCl4~moJ#5%2Wr!vaoFr11hdEM{c45MaKe`rH&|5nG&V|Ukt&1BJy4t}l5Y$WQ?&4=!?'
        'zZ6nZnhFJh^6_K?UmYqm+ZMIQHlK=+ge3yXA-<3A9tMv@ppH10y&uD$242=LNXQa%5%vnR96PNr*b_6hXCP}&gYyW&d1+X|'
        '_c_a5ZWb#mWZmfO4}`ca%@XA~D-477`UcXLesgtnCBls`#tjlH%P89HLf3iPquX*E8lf6eqQOC|AA!xK`A1Ae`CF-`VeFYG'
        '-kU0vIO1G@uOT$6q_Ghz+T1=Rw3sn~<dCtq8jV}Rz?4a(qcA~y$8!XYfS)`}9!uh0vVCG+;?7*ii$1KSdo;N!N|BmSti>5n'
        '2|}={Cy7JNsp&G;AxD#jbPs1zxdIy`c|RA{RjK(V<tDhZ?7nG^Pw>JP_Z$<N_bTsG*ZGO1kTcVlBnD*FQtfUIql``2=2`@r'
        'Tg|uFkOOEMp;njnj!(6yeb@s=rS3|8_69r%3*Lo=MGJy_ODhe-k|!+=%PtE0Zf1gF4@Pli+iKp17mCz1rgv~4qv2Tm7wvuu'
        '<GyH|h{p2dSyuB9!evSEPjRgX!Ot;#WQk2TE>=b^WJi<6*>Cwce8-n&<_PQJ%#pE<_sf-A3ex%BXN(6#!+EX?hT}AW-Q{%+'
        '!Cb_-sXi@?#JI7XmUSeVY^aOhC+iZv$^R$yh%RMepDIyh=$dcj&y*D8ROySXIp<Sy`ab2uAiRHV??MEZKDgGnm!)B}>0-V5'
        'suTzqu^MZs+-B0jH8aZ9fGsWx#PM7x*r75g5Y9<zG1@y2?A>nar3wCGxhQn>Ku6}>|5!|M4%JB}PYTuK(N&6|dZessP4O_~'
        '?*I$PDNM6xI6TH?+JdBd+tE4!%-p8QEtk;fo6F-~aoH{WmE~)u+pFx*&045n3fvO$MWMagMOA$_&A)QHym;)sCwJFk#2;6b'
        'mRi=S)l!wLLW*faNHfoEp)L~^4~D}YQ&iHbi~lG;f`0+fMp^5`HD0sSRx<j$$~t&b+iwx&yjww&%DK#Ztfz`fw6^xx);$wC'
        ';AHo3ii$-LrNK{uR-Od<q(^R3J(%n$VJ6qU!=btJl7Q1=59(dL0s%>IwSU2TKsgUuf<;w7@`o6*Z;9`C_`=>IQ=MxHCmL|)'
        '^O^Y0>r)5<u3gX?0l~8`M3%m`yk{{nOa9XmVuiW-Nmx4yW{hN7ZI)%35$X6NrM;tP33k4kuvsOvHwmFcxi^+K1rj}w-J=g^'
        'f8>LSN3mM5bjpE@J+9vJxa=?>LfzW<RhnS?@eLUoT3W#kB6T`Rwm>7A*&_`r=e@y1D%iksOA{yr2d)v^e(F}NoKj}trxe*o'
        'ChwpF_!un%8^Q(jqH5!S$6VIth3btq(Wt)$gjWy3?UdQ_+IcMGy8h#%<;|KqPpsCS8s&A}<!wUvh+6&lLp{~Rcd`w92CXS_'
        'Nnus|b@9Qa_Q^f1(6CD{Lm)v2m6jk8eLImn2Fuzv$P&<-=d)WW*+=!OpLA`*gL!qwX#52#1kWYCT>)F9iLAz=QZk1GL_D~x'
        'A#IR7p4nTyK_&z2p4elP$3hqCqg9r)^DqPbdIYa~hHkXHEI{F$<eixWn<zibwut?)1u#E#ItfG+nP!cz?w+-pCeVOaseTzp'
        'Qzn(5Fd>bYAD2Qda<C*OcuRSeh_Ucg(*-m~R~PC=;9FUde#ia~auKGY;C;lG1v8ZkNxLBW;ssFvyi;1EjsryWqBQ#qIB?I@'
        'C7@WXh*19IbA=>Fv=;zI_%`yd630Y|<WlwXZtNnROVI;#A4_-DrQb!WJ9$%_x*GZFc|wW9;wAkbPYbXFU$^Qv^tsqa%KGs$'
        'u2F=nLFya_x35iOA!KG7`Mu<#fEfox3|daT$Z}N#)iY>jE^5eK$4nGS<4|+XH?LDf$c5owGsR4jXiHff5a+mD|BFDk4|U$l'
        '>b=YuP2wdS@Gk4arj2!{Jls(wZF!IoXG{+d0YT_!h3{q?agQztC>3*-HZ9y@GxPXq8n3GND<>Kot;MLx-72(u$hS(kg;o`3'
        '`{(O~CV3Tu$VI8itZ@mkT)}eV!1q^#Fcmn|o?i1X)tS|qR5HJfR8V0JMCK(rG)zDQW_#c_ld`z0=H5n6tc>mV`<*jYW`P>U'
        '_=249yj#Vx>a)=YN{u+WO-eHp4FRcnL}gQDS0LLuxaRV*VG^^e`%QETSNA0=<lIHO0O@X}Bo&LszodKmEMs&VKaYx02)Ahj'
        '&{<26iqJY50yt@WgenFK`rfnN@*f#$fo!taWHSS7?SZ5h5lNhl2ae9t)5$DgGOCSN<+g15W?}V_0@CEDf{OIz`sA8YkvNhz'
        '<1dz!L7%WfliP#0RZ<cO1q_yJm#?z_vQ~^=HN4PZIm#M?1v&(pJl?2Bhr}`*HkLf3lGmTOjc_ujYlXPN9;JeSmp`IPB?E@h'
        'c(z(-NK`}G?*(v#D=O7U*v!|$!g&vDY^otG=9-Oqb&Vx=`%NFyjC*nQRrJFNzGP;!#&sbZK0(UiTvgu<X@+eW98-nFG3d8R'
        '>tCs%zQMdxJN1VG#9mnY2LdkOZ7%D3ovdhGQK)ZD;zHkZ8ixR2)f4fT)^|Ty8@<V-U8q{1>vYPJXcsdb{5<5Tsxlsg&O3$p'
        '?Hsw3FK$C8!d<)rgW=C+kKvCR3i)m?)}RPDs|4W;6a8Iw(ZWAvT-X3_sQ*?v#n~9gBiK!-W#$<{yXSoGskeuV{(*>00>MPY'
        'f4`JsZ0I&De@37a^X<(M%duiJDo;Y+cqsg)E+|p@#RM|=oeZma*?f=$WK^KFA~6;oft;5P%vo{Ly*co~7~)0m7Ua>{(&{k}'
        'yFd5JJXU^BF<K_l;?I2g*SP{V3H-2nCn8y04na<9{nQq4x(J=Tgb8bVReWXjBe_0hIT?UZSI*t@1(aG>sb6W6E|E(LO?>aE'
        'S8%ZDS-$L*^4%i3Waf6&$cQ@Fc9M{s@T))Eoqxw)CCHSL8){&%Dk7pBoY6>0IXZ5S(#HfT<ttktx0ve7-0tWK3A>VN5je=<'
        '{=#>z2z#y#kpOTri<CK+Vz*16bNxE|Ul$!&(Sm0@y8p)i$@vj|>@vxAog>jQu`EcffcFdra0`}@C5<C|(Hp_7F{~sxk76R1'
        '>D)T%ttQBeLlDS0{&|=s86wy+e7|bQnAcQBsye>J^~{Jv(=lOu!pfhVm?SDaWk8+KWyvEYE!-A~#KK{4RAoi$;V0$DOg$W7'
        '=fKR%F9=MJH4G1MUI;n}nX*PrfwSp#Bnl(6VCuQZi0<Atxv2N%cx|WYER5f+;2e1DFXpBmGT}`<-?DN$s1dIm@2NZTOD6>>'
        '&;G<Jhyz?VvRzJqT*<${wS_h^SI?0>O=aXZHbwSJ8g02*<|K?diB}2>FHv1tvCUMpBDlo8$H?hyot`3q+b{|45&BmDlP#c^'
        'T&y~q;gEaKexv}t6!6{R5ok-L%cg_IqW)Lw3$-^V@}AbnlB!tOj?&6)pTsEVJ1=bPcuWLjyP%p!CPzKDR*oyZwIT6l6>O`g'
        'qN;v~dwV$AuDN;3!~s*3cIfv$pWs|sdej#4)<TVDYk)#3IG!4?2=Y?n@8v&0QZeIo2+5##+z<{R5&3EDxn=5GZ0)za+zUz|'
        '_hX$HB}mVb?OvW65{_z=?Il$48DAz)F}|9H-gM%wY7nS6w3I^vCU>&n<!pR2)URhEeXIe*Eo30$`KY>0!oyB=Bw+t2PXPAu'
        'qTyLz$Q<pW5#aD7K4W^B(U=wjY}3VLhc0*%7S%NbYUCo4VH6rnWN|B1n#Vdd+BzuZZeiR?7eRFUCK&fFivszUV74SV?ji<f'
        'OUIgxRf0WgFj~_X!KV+56(<Lwjlr%6ssEgs*t<x;xkn0AHKbE8IsdI<EDLfkzt8(Me3-zgie$T0jru<swhx@8W_6fF&lnGI'
        'a&$DbR)%<l&~PdoiYXn7-H(Ek4uW?eXge7+@V1?@2(6qbnF*QLEWq8FSG28}ph&ZE?vmEYy!KG&T1S{m%2{q<&E-U5T|ziD'
        '@H05kQ?HeYu9x*ul$76S^<lCHeYA|WcIh;UpFaLMDDBF6YfDM1PW!GkFKeEwOHZ;`R7A?%<=s)tLg5mx3F9tgP{$=XX9e*T'
        'pD%N!>obb`gAU&!fN9C)2j;D_aUn9_qv4KdSA{MC><GVpRY$hfx<jtci?=I7cV!e-g9ev0)MEqsm8O!yV6)qSPS-{zPIpd~'
        'wN)rr^>?8LV3RlK_TD@U>&(ClQTrL8I<<i09FCP9^5ho3za%(Gj40)ZHQRdY(l}ZIqF4=04uaeX)FhZ0eV_?AYs3()=8GTz'
        'c<iW{l^|(!#yRH@Nw>O-3NR1Y1+B>{-aw3^so|gxVmmJvM{f;jI!jez$OO#`@uUNxW?f<<bq9IKorRk}s7%N1cw+CS0JZbs'
        '?H1*}Jxn~_@9RMIBs1@{eD^}8PX7<X?jR#(u9~<ANYvQ=QBuG~!#9|4n2R#$!P|)%zs|PmW!PU|g*6Wz#Q_oXnxG$}b+7<5'
        '7S@1Hlz?W<b>tb}TApRFRz?lf!=SCVG*-!#E+K)4t;`rh8DyU{91*_}6a$H(68CmmP{Z3@l}d(F6valpQ%^5s#`eXor<a$g'
        '?v(xGD}|UKK?AOVV!&OjnM=$i4%6(>Q2Ao(x(KV$V25u1%#`g8hrs;FNVZ_3x7SMyt^2Dlqm)Rip}0gdf%Tmwf$&py4{h~>'
        ')+kK67nz#nt@CM*9d6?IKQGW^GsvH=62a_c$jF}iYCFj)&U0xd7VS)_<_<Yqb?HCLMPyO>Zk7xJIpe@^CG75py<7@D@w|}r'
        '<SK9$B8<O*xp5reP;)mb)J}|{00h_7C6`xFZ+ifApq049#TLVHNJlEgmVUL5+OxO)fzY-gg!W#SSF|UZV<fIuK1Yu~*#L*8'
        '=eEkD(188Ciq$wil&adW$!&5*l(xZqT!?m|CNn+6%r0rJ%6BIj{(#b2F<I+Tl*iuu9Ffw1d?EOKJ(R^^#iN*%CZ7%csd|63'
        'jm<2Bu@Ec&@=H)T*$&&oJGK2Zh~#)g!Bz~IrNsjJOUwu3Y@@WuL?UHh%Roi+(mW2eQ73hz4kU)zgc&V_IWbreV0M!k$BtxW'
        'T>-Rj0*kMgm)yofJ=p>T7EG8uDAw{99yk0(S=TKfBBAuON?;l}o{(hB4d$7&dT@!BTW<}FXlpV=iw%c5I5y<3I$j>MDr3K#'
        'FL8A}X?65VjUZ6SF2!l);v4;*Y`(ZW|CU-g*o*T!@gi&+F5ff*!1QF=BLG|(fR#4<lAfo0zz%O#9Jl+&Ur9^d!&*Tc0s~eJ'
        'X?4$*)Ux8+RJMAnVQu;Xlf32vE4xL4Q~0gV;uXdohq?(TD$}sipcqwlYa|>lvBmtWm&8!rgzzd|kk$SU**zz33u_e>?wMs)'
        'gTJ+`$-#oxWmUa2JYv_3y-7sbnRK!7Se0CQtvZr9vxi2mCl_?_K_fdk9iwDrQMqn#@-xbL$9j%v^!ogPqRXK}$Tn%%jt)%h'
        'Rpc-vo!%D&W<7_!^P{u=Kr&5GO?>v6pL)~i(dgmd!T;w(Jp9$3UrKq)ZMOuJjCHCSM((m(lD=-&sg0)T(PgC`!A}2Dsxu3g'
        'jAJ7WEN7jdqYXSI(+-Oj=1#keweve(RAAfVQMa@5RG>euH=+jUTeQLBEB`|64w(v*P{@g?H&)$f>?%4u1>2##|J@3v<@7OX'
        'f!4c6Qy~BOJC(+*t@G$H$`!Hy0p)**%?ZjEn2$$LA-JJiHBnl-@%KwQBjlX=zk2T24{r_kkE>+LXEb-b0j8Fw-fpcAj5dd~'
        'i3In}+av9icwI<?5|)fbtG?~4x_uJ&YkrSCw3!k{=Tvl;+a<=BH5u+@8M6&_6cJ;}UjvCnzM&V2fS}AEbp&B+GN8T5{D}%H'
        '<9#?DbS3uku`?>(X2G%K6bNzE7msvh^ViR$Q706zrvSGlZi6ArB$G*=rU(;Yw*LHP4B!x3?Wn1;HhLYyJBPi7*=Z|k12A(5'
        'XdsaY?hKCuZ$9cg)_zJbb2X1N_dR^v=hZzOeD7he(WD`{l`e0BW&n#vjGu%oaP)~ZakpICLulh6uwR@}T6-Arh?5wsR9xg`'
        'Lo6iGT-b~_UGLxfOW`gZDC~8bQ`(L$r6s!*EaU(I)_n_~u9)M|kXv{T$5hX7kAj*UvV1bRlf9`$l)u!KMv7ILk#cq(YJl1V'
        'M;@CoyB69y+Q#g#2CcyjX;6p)<dpMFtd=jK?#m0ku(!NMr0{_9C@smqr1loGFt+ovAw&6llUVW^>%65=vP3ZmC{9z5FjpIX'
        '`u|d%<wS{FvE@o!!Bte{p8TlwB28^#0J2lCxuh5Mubg5b+h(*6%SFp!NK4Ohw1dUjvJyEC*lH~5@|4+fw1hl~sAWSlzO<S|'
        'NMM^|idzHF1Ev_8)1mRmt2QIISjDRu%A>9<LH$lHDq5NsQi@%^SL1;fo^Ciwg97JAn9$X<;PY;9D%N(YOW0`OSwU5uOfFn|'
        'Nd^&J!?H~jU!G$&+rzEY>O`*uH0=#zbdV@KiawUlV~}Bg?~NJu$bTBEK437dNZ2A%V2<gJP}uw-WF2Dol%(tqJKKPFvNAzx'
        'k*J2Y9wkJZpzXXw;bj$dGO<Jb7!9#9`g@3^gbull-#cvO*7;DRl^=bDnhP+3(^(YW@Mt>T004%@v%Mu}*SXo#8>Avz@hv6B'
        'io854szoq{m+1PcNih?ewAQ?Hp1<mND1D#yMKpYbtZbB327m|HTf$J6QPlxRD2g}TAw3&4n?cSVv#}DeCDfQuuImA=!`;Ro'
        'jl6`^BbHBUa2=%rIpds;2H8>4-+PbZV`@-NgqqKtW|~e<hoV1`HQS_j3QPmm?TTj#l#yXk6hEc$(A<L<n7l=hpU)_xfZ$F{'
        '`rrjjoVOkVU-FmBU12jb?k(kS2hdx8$%w@;3UXJM-{ce~H5CfQ)aK>ToxHjSIPVB>1f6hk+&TD|UgEd^ud6drk|f8CC`piv'
        'h|KElIn4C`pQ?l(V9rXWUCq%|nQ@RH;Qkz}>1AXve~&C^Tdg;!BEs&i=hBg1ZBcf&0tU02eWl-@^U82s5tv2TK3Sk-v0`4;'
        'b`b5YdFXHu!Nr3R*W>(KH)9SySM`TS5#-2BW)OIiXVAsiXfZNL0m00Jq|PM~*r3#m(H`_30Ihbd*Z8u?Qmh+;Bn4v7f~i~y'
        'gQION3x-Fh)?8Y+xTb@7Fk}suLYVpT5d@0_O`v?}aZ1=hTYu_MX7Z01E-6O8hr7AVC@Dwq|132od855l2S`f^T8>G-3bU`H'
        'Afu`&yMSdH+;V7hi@|Pv8XDT0XD8#DXwicF5gXk;uE@Sc;!}AY#VBPItH?%tBEnBLhMF3Aj;{!lL_5TrvCRtJV@AAZL9?p~'
        'FvOdH0P9veh#!EHOa#-07%PiA=)A@y`ErtF{>UVBp-(qEOHPPAWR=ce^h~#*FPi7Bd%Nd>zRj~mqTuNQ+|LIa;-XeC#Sfb^'
        '44ihhV6X7b;q1D>KV`Kz^Fl*;ezSq2Gs}d(HV2<{bzaSLl0cv4VVjD=9^e}BJa(;m-PRWgxR*^DFS*mO_omDjKp*wvA^pQN'
        'We!bH;d7@rhjN`g%Fqu;dXwdGjIXd$8p41z{;jDjd$~Wk;@@<hcIB~zBiHcnT-pkUP4zNphlW5RkY^hCW=+g-A`9?dSRuZ@'
        'T-upN(|IKhCIWW1tUT7No<7@__#@Cm(mzVAkE#Gvzh@B{t?=sEx$NrUqt@M`Q$QQ646{y0r<v_c=~!an=B0QoN5^mk^Cp*R'
        'vIbIbnpJnWcWQgaY#ch$sDnxLAnqO@ayA|>ba(rdrt1HMvZ&6;OgBCj^taxwtJ%D#sHPa-+%hNlp1Jmsd}{$Ip}*F>eCNaI'
        'B3;p6sIOG0p8dWbY2Rr_V$Gbg_>3>+5f30ypc*%vJtOF|7v~t5rruAEFOPeigX%A+k6>xn1@U(?RC%y>fp>>Yj|q||dw<JX'
        '7bKMO?Ovr2u|4kUHIsPq9aU4epR5wak@wScYr{6ZQO*p$Rf{l~?!VWX19`tH6NNl<E8F^PHQp%O8Zm0TT?3gEIf~vx)K(to'
        '^Ih3Bge(n2kv*c~+ZCecaHsN%C<mjN^B0o4HL03$yx61UF1+P8t!L;pRClmkZy`+F)VNRkCz=o&X{p1VQQR1IO1Us4@^%?6'
        'PbT7B_+~qhxT2!`zYIWTe}m$6|EEHYcXKnBm-uq}0-l}q&F-ova3PlAI;1by!6vtk%G(gOqhdZv8aOKxy8R%Y@uChfMWZt7'
        'u*(wyz!bG&0<Kmu1~5y&zh{2sQlx4#(OuNxE_Hzp)e#j$!f6xva$c-dxMb~63(39F8AGpwYs$q-VyH}0B6=w@@O##B#IZ*E'
        'RFNJ#xAevOv`Po2v5{(nr4hLocLQhG976fM+5W)_`@&&~##OP=k=o6Ag$h>KY1-a<(uRT>$=0_1jL<00(VuLV_Af(hb5njb'
        'or8_8RtEU3<IGI4zUr}%U=AJ*M-W$O#^;coDuU>~h)$QOPtB_z_tgmLY&N7)Z_bMW-^+xglz}$EFw3JPXD9lC?4dJw>*lA2'
        'jC<+(59bTdvd8}9O-7GWt%Jdm!WR3{0Bk1If%j-VSZF^*#DacS7-rA75;#SwO+_&<260JmvJ~8Pkn*{8KRj;plO!4keYtVi'
        't#Q(F=BU=QU@=|0MA%X5fYbwgFX9SHgk4EB<i5-jPfV+NoMHg!_vZlc<8Y79ZMu3jI)=T{IXuh8h<>Gdhm#o(eAX#?=dKZz'
        '_NvGN5rC8|s1|}fnT?DBzAiF+uw!O2jrzk&me^FB=BBAwB{YNQ(@$nAc+1(-3QBsZ!oY9-HHa9lb{=J|onx_33?J9F*Dwa='
        'CeZUseAT`dlm6x1mq>a^{wl{hqXo_Vp(iZ6?s`S1U@E#(EC`pII=a^e4A`)m&BN{A-M*uOI%80_Q?_oMwI`2>JZoIe6mS4q'
        'vr;p7dRVG|PGbEfwbFIIliCTgAoc%DiCjsALjxrj=(e(*p1HM|3v1${!E&sNUuhU(FKruIK&bo!ZWpY<i$w?FH$$Y8#m``t'
        'f-NcR<+IT2e!>F9Jzg=M<>#_E5;k3VkCqBZNh261H+XW)v*#mG3GZSz=2Gf^4p+ZyOuhPO&h)tZvrbl{vv`h;SkHs9jNbzX'
        'whJEAvZru_8IsbF<&YO}x?OsmTsBV}FgE0mg?RdF%+6q|LL$QzyOnU2c{PkBVk7LuV)9~j3#M6gPR4f07pEWu3}Aq5gb+dq'
        '%A2L4rOzJncu!9rJmBU3#8J?N@<%=^xXPEszuONOI;Ef@@NXLv$Kv(7RYB#eWxtmKlAWjIw2b)$lVa`@)=sL0sHLQyFpruG'
        'Eflf~uqw?)>E{s7hCvQ9C>b0=H31U*T)hCxz7H58lgP}UF}f}fRrRx-+>fc1Qsu@q<T2xc^7B=n-V5&6p(Sy^z^8&De+4Rx'
        'Ul69w{@5+g7j8=BG72AoU1L`PFDM>io)l~KD)yuW+Pt_qDr8TrG`&ce!N!gMA~BG6iy;=RrracC<cHmS@4}}(dB0r+<Ssnh'
        '&Bn@OVuB#BQ=4wZIGOl_BjHrjTkTfwBCVPjY^1%oq9Ii)v3qPlyp-pl)6S@*OW1F8SV1^k_c51i`RJ8|TIN&LaiG2|39dtY'
        '5azogX4c^#II8Ujc{@?u-p~19DT`xzQx9k&>72y52T)!FuwVR+mwAi9c)mi+q0hklo8Ep+s!`|AOd~ILVn({mx$Wy+ZgRmK'
        '<w>0jBw^ZJZVzBpQjIlh@9p$TNv5yzn^A;Oj^&|QGx>b^kpA#E-(=+RiR+bx_Gcy9uH}op3GlRLC2+nrr4hHXPj{xhM|bd;'
        '<Nq|bh?<{tj<~Qcq3R)gA->sqXgY?qaibaygM2P_^6;(hWy>kM^!$Af>+amt@!LYp@Ziicfkei$m3moO4%O=(MZT*2`u1TA'
        '8dC=g^%JqyWsuiWf%RxPuia_Ty!Kb^Z8-03&M*Yj@85JDA}(}oW?fX5+oG49GVPH*pa2l*E&X<|Z+&Gbq_0OhED*5lv;CRI'
        'IZLbz0AL^W1DjfWty+QtO#%=V#sdeVZX1(k@uRkaKzLPBA0<(qwjO2&`uROgL(Va#;QG#uFN~Y=%;+}6jfNo<yX&1*K<;*1'
        'Bx2aVBMQqkodME(ydAE<*0x?AnX3&_9ppQxH-qj1``rZJfjTkzYg3OY!z5*$tnWX|(Z5U&VXy(J6Kd0O=N@#E@e4*(x6Fwf'
        '<Z0%EJusIR3?L)QuwC56$%95~JoiuEMT&I;3UU;MFJqB?0(*FzZqXtRbV*GT)u#>((XIDUFa|?}g%i+$3*S0TQSYcURhsWR'
        'B{-^FNg7tu`#wnpcyI;-W7xM1c7Z3Y2TdTeh~IJ@L5x8}Ik~=U6X(smQLxSBV+-26pYslB)5t8?90K;M+;2SA<h6WBnoxE_'
        'UPk0JX2YpOXDWG#>|*S}ZD_-?nxYGL!r5z6RJ+bhgEEjJOYgG~@G?EAV+2N&bgfSv929N>45HYp&~$rs!#BrCDUzcW^B<h)'
        '$K>Xx={|w5=$JzcgM!WBD|1w3tpCFp1VWDH_$RgZ(Vm)$g_!<_?oD4j2BPk}h>*<13LeG{IeO?qk(x=k#GrmbxW0Vl#LCSh'
        'd*%kS2BpI2R`cM+dB+R7$D5T4b7!(LzK1IYhHVFOQ`*yuA*Wa<Rsk^ppnC=#I<{sJ29r}Xyx12O6C7#xANGsoTth5t8hue$'
        '-aH4sY%1d(&JHWBH$kYgFhOBF3w2TurI`6bDeyv6OgO|~V-k`)j?cQWf=Y{}HZC@`teDoNgZX$~R-;oDEuayK!OgJdYa5#)'
        '!P!8=c)}gZZ{+zht2^$1REl+V??U1m)?s9mQcK^)|FN7w)*eDi3pnRg`_(K%MX$Isk07x)I4jfAhG&wCQ~sj2Vp=#3#=ure'
        'oPLE8l2<TS0p~%JnTKX^)02_$r|tQ~)F20KN=1+Il&}*W+Ta*u^KNHH*?x$W^bGbt8HSzjz|P_;SAs>7ipB^_gTj|q=zI)c'
        'YCt#5HRqT9D@RnaSLf)vl8#i(_kJLz8mn}NvxSi%98~f~Ic%K^BOAhT;%a-dtUrft{3nBfE<tTvxPJ^vRANY45vspJF)3cA'
        'iOUB`yi%+m`m+2_S)2!MAoww-AG5o)j!hzZ8D^KaCr|AVue6*a6W2QG0>cZY31rP+Nb%_{-HGEw7mll+(6IPQDx2|b9>9jR'
        'VriJf%k(+JtZR=NfmnVbAz!m`odSeIr|<Q?t)WBU*F^5vblFe42J{l|IPH##VMI1HgPgkJ=pdyFPZI<`Xckp6Ph<$UqcN;J'
        '+IG+t;!0au3V~l31Wn${;WMqC_*>m04g=XbU7Cxa0HQKL&X8DKoBMKkb9c(3AP~ZVpO}@Q>02+b25Ov_0`D+;7QYAcpxOPA'
        '<d2>0J!4wGCDV0$&Qwl7=$@a^aEBgKx1MaC6p!v$9%ZU9o3Ao@Ev0K`L@5c0B9-d-Vk>Y|OpZGXLrx$!9P1B_x+@(rrfa$3'
        'W|&CRv5baU{cm)UZP}o<w{=KtNN_EHd0I_E6~Bf$oRswvOT_{Sua}+M(jK5z)X2k4kcx(qhx>B>1dGKj`*YhrDQ(_PGm%*^'
        '966XvPFDfyCRb`|bZN32E>D+mH<%P~>tHFh22vPTY5E9j(VQjt)UufZRtyu65Xdqehs|+r5YdFaN-po|E=?^^v;yNZ-Bh6('
        'S2cM0SbDnANtyR%=8Uk#@<IfJf$4jH)y^rD&!sVwbU7?%v9!ArnLX1`91rU1Sxcwl-Wt#3`L%BbBQy6^O^MNU_e)ed)vUNk'
        'VAt95r3GwmV0dd$f*4GWim4G#mhzhsBo+e7&D!7^6j`DI)eb+ueQE18toK+jv~RPM%8bzQs<}rjbzz2?&O{TAa)d}jmsfP_'
        '+S7}%%!a+D1DU`47DM#5%B_fh?KzaEejB~4P8G6cu*nEz?M*3FKvA&)K9EmCB)jOG-2ox3#yJF$z;O(M3)A_er^p(<zeJ#x'
        'mm*T+L%C`|!gm-5flRrxa19AD22(*N`ze5xN%Owc&ZQdPF+*aVsIXRqo3W=5ohlE<sV^lpk6u|;G_`K<^LDdJjrMzwkfvb~'
        'lI;*MXEqG`ww?(M(eZd_7H4|Uwm+8HB&QvOnSruHw1w;PQ>q<~<r?$^J9Lzjk9}H#(JDs^<NC>Zfko`o>ya9T=RZayqC8g3'
        'CUv?Lo;ZXPb?Y_8JIWi<m}cso#<(Yl_$OgNmlAuXCM!`5Md}SIP2}JY#VcqURHfrrunsg6Un20bRe|E_Qcl1uPOd4E?nV?c'
        'oL;Zcq(~a7SHMenDJ7_~V>IY+EG78S&3KU4-A(jw$Ii)OFC2T-ncGf<nW87QKcn8h>M062GMkam6bk%O!@T!jlcJ`KR>i_F'
        '-%A?T>JRg&$W8Aiuj5txBawYaWkEU0&hR)Y5oLg5VK<i7n$SUaW1{tNk50yg;gC@!20P40XVvNkL_g#dJdl^d#YHZ}zyHYn'
        'i#in>rT8%FaZW?AyU>=`cd~5$<Co4TT<XSEIc8i%2IVD${zwU&XUKhz0D5pRo=PjgrI}oJJDeiIX4u2vkp^dIN+jdPfqiFG'
        'a;zFE2g9v<ktN2`{bFn{Md5uu-4Pp6LsB*dL(!Xw@poUg?1xQ3S>ApQpJt@C`l1w=eJ_e&c=ja(ESz{I2%xoW<Mp|Ij|;yh'
        '?n5ia3l5MFfqmZjf2QIX%qM<ljAWmucRb*c67028CC&`KL6162`jnZIvRQujLS{h+zz%sn>5KbSsv^;}8Ju)6!@T=$K|Upn'
        'YT_qzjQF0-1V#m5%8#R%`A(EA;-}fL-{H9ypC#r|(6K?Of~1mG+;sASy3W?5L3u@FF+?)U@Hl~MBlaP*gGgT(;ZyebeYkxO'
        '4ZftcT(-z|F>=*&LA|mHCWP{n+}rE3PYcvO#H8S^5jnF*>54zd07`aaonXnh#!+wn1xfE9>@?e|Fo^Z>?$LGJgo!Ilp!}!z'
        'g=clvSjx|8#Iu76wY+5*ruG_rt4B|{<0LDhH2O0+#7J5`Y!rrh^w$aT3S@75e&HV!6i_FxZlHR!fAn!qGYJx;T&u{C>fEJt'
        'iZ+AT?QJZhOLc>YPOO$cOL8YkovQ}x-?Yzch)eUky>o%>Q9&XL?LUh{Sf8uQ`l*Y%HEV?J1PMZXNmu*Qj|YZQEHAkKN*taD'
        'kfmegR2W~;@u*g4rmGfIND{l9xK&y5qaCPuv*@J*MyO4PDM^%;q3+deEq>aWiPdJ^pv)O3UK`#?B@dF1jkH1mR>cL)-A;)a'
        '7Al2cMf|hbN5dc`&!U6Nf@s%*)$NAA<ciPASRh+1rMnsW*yQ~9!LIqPLWs4fPNc_S^%Yk1y6DSuD#3eTcYb)~zJjj9PoE|N'
        'ECwBKbP?RV7%Tia9-)K@41=avrfH$_uzRM*Pg!Ekn;NS>=eV;P+l=tpTG3Kqc-g-w8oZtWRb>>8U`48&5B{sSwb7n!u<NF0'
        'bIM<fom$1y`qacT7tJLgUW#)fW}!=!70hv7T!<QL3hT@j$8Y|Nk3G=>pV#ZQ<>Ue}Z9f60S|>6?@me|vMl<mNztjoz*Wgw_'
        'D8($o5=R`vJkTMJ^jaPh4?1gZ?O!y)eEz+^P!LWszWQCY(yA~)MY~J*i+!ML@Vc|k=4yPGCmPzzd}4lF@KV2^B;Nit{O<+U'
        ';@n&lH;hmi(U}ceL$>)Sf=<m#UMhtK4BXwyTZ~Wmi)eF7$hzgqgN>y0SO&fHT5H6!7*A)q$#_~Bwb``8y6rB|Ty6oNMLrQ1'
        'f`j-J+&l+2sVyBZx|zsV*j#{5BHb@5*U|!nwqfyhx)r`dML&5I#Kkpc9M@46icxxMF;X3j5J_dLq%-k#q&%5r7yQW(+FXsO'
        '{hW~GL$Py=@iXrJA_is;>u#N~tD<Q0Rd<oZ?J;7EujP6Ub^3=wd-<jVe>vOFif5|Y+2o|^7$xh_JdNt6z?H7XPK6^cHx(yw'
        'CRAOI&o1$K%l_uu2#K;{T`+)!bP^t;-G%Fjc7KUV87F^^oy>8bP>c=RECOrv?Z)G#^|L4i%`jyA=2_6jv`(p?vKx(81MF6s'
        'x6|A|e@;vP{YdxlIf?y+F)my{&<yeI*iW@*A;^v`8!+O^2%(-z6Wbt0z_7-r%S@wgtj>};1s&6?P%x5hr7c?gN46UTR9(GW'
        'eG1=a=2Ah-hdS_~30<$&ja3}{g=gOA<9}Y|mG$+zhY#c=xOCQC=)m6WdJmBbFfbs-b*@*~r`<)skv|2as?RPbOKU|YRGoF8'
        'eASvOF`r{}3zqn$2XdKEjhZ?9_ErR?iW-TV$mjw{uoupjX%4DV_)@j^fN3)HQ)ms};lN=f-OuU_7h|zFm9(;%7N(%CW6D&s'
        'Zt8`u<UY1_ILg6_i;7_u+dwbf5-`~3CA+6fE=w$CaLQj@I0+aJ&Y7Y-iN7uM*;<n?eDK*%@Q_)+y7-~U%=^SJI(Yst!xhrn'
        'o-=gVK<mK*f%;>e`<gGz>ZCI8HxOklk0>t>Pt2dQgmkb|2Z^UHz&jL$#D8*Q7Ibme2{IJvDiTX!N4z9<8dd4~@Nj?v4QG5r'
        ')4+_2RxayBYumW-VtweIL|(T@Mw}C0gc5YgoEGy>rFmf`KQ_AnKi!M4z-^~drIukq2s;7jKma(_zOpl#6@yZE<2RrseRWmI'
        '?oTn?uZ#O1FsV@}vPZEdK5N=fdn2BVWb#W*<RHeNzod8NDJG~cb=|N!d*{q}twYABrWza;H6B*YCr6Or5K_o6DODR|5vx!8'
        '&vXlh^GT7yy?=;>F}!I>*=+j1+>}v>TQ_^VboJBCek2=fk($IT)3{v)uYz|vBfu&iIFEng_V!U>GVlW72o6dAU1y1<g}*}C'
        'AXn4~#VwpT>hLa&<*eSHtS_gT+Z`{gX?Bv6S4|ujS|2)ja&E}FAd^d|a~q=oS~~1ynV0~Vm$mxJSLJuO`XRsggd(rsqTo>f'
        'JTK`(9YgapO+z>}@4iCbx>zht^gl+k+D$RFuLseF_;}LnHiyBU(ZpdiFRQGE)b7G7;f@9bHEmmB@ufPPGATwJrJl{3P%A>P'
        '`w$O_v=5QidiRbXr&B(Zn<|;BQJPAv%uqCd1$c^(oldl2%j6`?D%|qtv&{eQB*Bv=3vJ1!lY|;<DLbg-y-T)%_8c#3C3X~<'
        'Z;n|T4?E7e!rg4q<%_Vl1~aS+wwnd2A_q0`vaM6C;!cdizWMSi*^}<mOrCeNDr<{3Ga=A>=kb}7U3t#CGFkNi^#11Jd&?Mw'
        'WfL)oe1gUaMVBOg5mL)i_Bx)kvZ-jf(`kKU7&(h*U!$V#n_l)^)hLTE@mM>ci`i-v)(LHlFQva~4|2L7l|r+l#p6B@Mr)`R'
        'Hoz*Ci4^M5a5o%oL`FZjU!@qQygPe#7i-d?A<VScV{crO=K%wIdfX&|2kqZG%&HBoQa1D4sast1aR2+t+cgP~7@P;HT*?!)'
        '`}e2=J{9Xew{_yA(-|VXsLxG<;pB)Zi?x@Y*$2Ax3th9taKPP|F4d*>*YG_+fWo6U9|XsM6#v5cMm)oes?Vx&%_6jV5m^|;'
        'Eck5Dd}2DUX8E(iSqG;se3P^)X0K>(8)CC}n&tR4nN;z^v()gKeiU52{VJCfQ&tA$1i7DVcD)})7UGU%6kLIPl{M3Qkt3e6'
        'V>Jno)eR2{A{!P}YD+f5bw}AO2WZFmXuCik>(<W1NSIO%W0p68(ST;7GGWWf3S9y#f{mudf|F8;EfeBuRtqtQ%4yd2OpM6#'
        '9@MdEEjXtt>@8)ORr|*xMK+r{1re1)6M`}7mpmuXxy!j8rNCP4KW<6qI@=cNvTw-8J))oZDYu^6w?e?RUpY6~$g|Q~TP`O6'
        '4$reBtI4e%^AJzF=69mp^l|*0!{E48h33{Fg6%H|OV%7lvE6Q0=jGMtWf0c~o&syI;i7D~G_rmeS`Aa6B<nt>K2}@kI;nW*'
        'C*{Fjin=)YQf*`Kdn;#cuWp9KNa)MS;)|zpoHCwq0G7F{>()^x;iyeNI@GwOXERz-nX3eViKW*ay`HBKpUf2O812i+990y~'
        'SzRexyG41W9Lv{hs8vgS)Wfl)y+hr1NYCu!StMWLA?^)eD*2bUaKRcGGMsc00sb(X#-OA2C16x#3;mN%3NoB8x~016?e^_>'
        'P9kaUet&q>#4JQmfiumN)+XPG%N)n4uXS>rI3C2>5dLiZQf)Y;;<Ox4^gyc?cG#X=S@Dw8H{*Yx$u$7(!cDxIr$*gv#^zAu'
        'R=~$*eI}nM@(M%prNO{p^$)0Ny=|S3!g1)$-bd9ig?do=d4L`(Z_K~cJLE6Zi9ooa^@S%F9&OSQ5G0Fdq(b<hpAW{ZgAu(>'
        'kYDjYqe@hQmBeI*l+MHS5*|9oSBEEVLx?!<4Mmf}7Dd1$N2|lCEp9#xUt{E0E5q<xB?=Fnxf`i9uWM84N0vg1B~Yh}VQSc8'
        'g#xDSvmLsj>z7%@u2%I)qyV*cmm%_9p2SeRF=ZcVOT6T*?;+JWyx)kS<B5v)RN**!|3b|VQQ%6-k6938dbNn_rFX!MmBphK'
        'NuAxEF8My^AIyRynNt_o=Kju{CGj!wOg;2q?sw}apv+g~B3xeS*ci6G)?RXocy4y_#2v%C-=p5wQius6vw2+Oj+4Pv{S0+m'
        'F%Po?jp5k41lTv8@U(2AXQ7q;xch6?tdPsWNjiihTo#yGrAHXX?G2Cr>bHEUC<yL(3jX#55V9x(cnh`&`YezMc$Try|E1JQ'
        '#tO?IQQ2iTWnh_2**y~fs1RcALHj~zv&*U@_-3h$KZCZ}RKAU<ELKGcJDk=3bFff^<Qgh}Sui}d#c@&E7jBh6t~?@oG17#p'
        'fF0Gpo%TVFYQ@ZuMJ}4sDaQkzj%plOz+%J5<X%9Igrsh`SFmZLB5W&Mkww)~>d2^r<5-nGDLXnIVMtfP;R^^vW*~uLN#JX3'
        'X#GftB#Fg#WZqS<m4<;<J~Gc>ltC~vrzb&e(WI#iIwi=E4gq-tG;=$f9E;|&-NX{hi@Eb4cRL$Rl7cqA<n=Y@BOnA)pv{0L'
        '5cS?5DJtA*s^ydqG#Pb20wa`9sB7{v@!X9Qb*czy=Y0+nLY$_H>!RGq8GhujrttlH*uF81XK6!wd!Y<vUn^^?Wqp;$w_N)F'
        '<UE-ZoZ+;*1Zc^JVksQfR(cGxWcsUl=u;s%7>=q1vz1DO>PjQYUXWSz_GI1d>xBoGjRXeA=ZUYVkSzPx>nTJP(k68R0sx9g'
        '-p?2My^bpk#u`=DqgSE(Qnfxg=TRDYj(u|_-}uoB;@_d<wJ7V(naVqTz>?@DL{i|uBH3NJaCFMR0R*55?lZa~6xN}F$H9#7'
        '9fhK?#(z;f4ZLb&{4Y1IB{x`E7xTy5A*~?}E04qLHgk;fY<FQAtKGaPAH8&hX|F{7Q~yoYXfX0KFYi5=l03Te3}oOC<LZ`)'
        't1^genC}+C<zZhyceH`8RmS2ms^K%IoQRmvBDN$IdLjL8K$9_s(~>A0=8`slg&>|oc{o9ecmCHTV}NysN}sMltCgD@ik9^f'
        'y$kZk97B@43sIwrwW$VKI_BWjT2$-aLDe1)zgWA*q|Ze;)<T(MaPuIGG&s)jYOd`FT{Xvb<W`mO8nu}KAU@7mDmwu$Z^q7s'
        '<wEHmBE^Ahdu7+Qb9k`RHkZh`RHk5Y&&5swAn{Br!*BfDzng8b6io;HVC<Y@+|4fBW%D^2ip(>nH*YeMg^~6BXT?7etYEhF'
        'M+#<`Yy*Y>I(Tb|*9vM+)^J1+Bm0^ab*MSU<WdVr*RVpI(J~Oi4OPMTK(`LU!zX~x8RYsD-s_na9Y|qizPw@`s*sn_WyGkE'
        'u=NXKhSgU&4`fJU=_0Z0-THqCl46w9^vPO0ccErK$xmPKyYyD}@!c~uFt67+r(+h~*j|u2oip**oVWkAjaq(=i$gZ?LQBK%'
        'Uowx+Oh+^x_$i20x+#z8kz~T@5iB)?O(_~%*RTmt(5EwOT|*Vg)1Kgqo<wBUpcvvg_~p_KHF6dUaTOLAox>>{FhNwQ&~!>l'
        'cg)wfl(}2Jmk?l~I-4=O6%;Q%);LMFo{;Ire!;x0(~8qH(c8480OOcX)HHYA0Hkk*o%8AdFPjf0RY7V=Gja~3sJ>MldnPR?'
        'r$q9_MbWv~UURm~c}#F?WiRh#Ei}VijID6*OD;F5)BIF4v}C8*l1d0(rfc;O+bcJlrFl{-{HSD43nh*)euGTRshCN%9;79F'
        '+Uj*kL<;%mH#}D_Vpq9roQCEc+@=vpKDx(!!2UH~rPy2>CST`?)}$rLqiLwY5T{OkaQ{;3qmf6CVvwm?0NFV5=C9l-!X-&b'
        '+v8;QxZ7GtujnO@Dfx~$rQHMlD^;n{4fnxGLPU?@2-g(LSdgx&XLfg0rT<`HaPz!{Ps~l4A$mvFf*ENw{T57h{^eDaFI6Mp'
        '=BO{ocP^7~*yhSofHOaKRJsL2l2QiX3`-EEb>f5aHf;t5SQcsrfCW{&{h#;9=GAuaCrY6MXH-RHvMSl>2og#GtH@w#wsC1)'
        '&d`utm@q-nFr48OD>O=*BtG#ovQ0bkIeqQ;qK;M{cAMp^U{O63!yC&|u7iLsqUGaNzp~UHN_cBl;yB;CNjceUWS5L2{6LK^'
        '$Bwo|)p?u{FNUc!rH;ise?}u)9wPH)albB~glm?LfXTnC>UoAMLr0LXxLX|Ldo(gH#xDq-!5~;Vgf&MR4zXM1@DvT-K6=dB'
        'p{v7X(^5F?++Jm{8TAwuxLy)waG+KRskw;|izJ0BBUa^Kaer$-l>@dy-o!;*gC&Ixv9weKUnqz0QRWt{CjaZ6L`Pt%5n-If'
        'k3f4kcc)<huH4{JmBtUM`{`V0t-Lo*S&!P+4TjPYUJ?i$b#^hPOik)jwhK@82Oj+v-Dh7*Jx8y0_V~u1TTA`&p>GfcXl67`'
        'ox`i)n96SDz<0BIEPyx);54D#qr8|LD-;Qli5z$7y58IzP}}R43MG#sAvttJrw@tO1>C{|z8Fq=kryGiVJPxXDVjq)bkBd)'
        'Z0lc%7Yc@Q*5%3r@<ah3x5L%{Ov(u$0T@G`ppwRgL%LlcbVN?h@@Y=rUIKY9;l1*wyfG&RqXhyWCC8~*y1P%L1_qqv5q<&@'
        ')|hmu1@vZZFi4=SkUO)yr~Wo!u*8&x5_Kul3TZBAO00ZETo7~^+BYLO%S?ey_$IqIiM6APzx8y^=IW3od%9`x32MoXGxrPf'
        'x)*%;a0_ICGN}|A>vtGfoGMqHZ$RSU`uEr+;<Gi+s$HFj$y4@_ZOG%Gc(R!Ml}E8jCx%Fo85*@i1w`-CDydVKF9b*llky3_'
        'L#H>NcJ^69r<99ae0L#MdAr+$C1Y18QK*_ydLa~z3obF-wQ!Is<6_H`gGcj5r#jTb!Y<P_E!I;4(aTSBh_F_VdxVofX#0}l'
        '?4n^}I{x6|P2&J8O@=*)=NGuB#a9oRu(~*+R>|9}2Aa%oF9qgpYqVdv&IKZQOpW<qJjD)gaL|!9o0r;HWer1<3B(Aus>uO%'
        'q86W`n>Dzs8%;vYE`vra;ny@h&0T$X5H@Br3WI&lY^*AwKmx@Z&iZg<qD5X~n$A8w2`2j5VFMbZL(pq#28Vhb>W=(ns~TiX'
        'e{S>EnvO%J53%E5J1amMMRz9yH>A5$%WW8!S~BC!fL{$RTst$iiH;i*t`#ei=m>=^g&oDLOFL04HH@4K;t}>*dI*%9+xrhY'
        ')QZy<HO31@^2xZyectFtZ6N&@vLKmUo^K8BhW>gEgq!bnvITUvA1$u=Vyvi)YeVw5zEWq-agz=Lq}j>`)p1r6^2w`aWzF$&'
        'O;yPO4IUOP0?E-4Le>Z_;_boj9FBPH68d6IXGt3}QV5NLtGz623|y~ElCKllq@T8Y1Pe|Kv5I%_ne(UIbsA!}xgiOYn0rZn'
        '@|ym%eXi$<16?55vl$C0M;}RY9v;WhYoaT1F<9^}7DW?awkwNiFaS5Tm`>LUmJEOAB!p-+N$|(5$1(SgTL;YwMwr@c6;4XJ'
        'fFF8<UrPM~K~y&)OR;x(GpK1H_8alxG|lp%S@AwR3T|mMnIc06F5m2Q$N8q5d!!}n-Ha3>u^=2l&4bh?e06JN*uMhBps;5_'
        '*4zm$0t{X=B}?U#{HGW7Q3MkUXduzr6Ee^nyqI1r=3mH&TmZrYHIx6^Js-NReiwhID`1K>YLIOc^lr&8;{-9nzp0rTlh$83'
        'GcNfodBouuoN&Ti+F|2M?CBbBsR~wSu6$3n!}aZbQbTI(U!PBjX=*ZzlP$?KYix*_?}WAa&(oyCE}03su_=*(dTce9c+q}i'
        '33SmRO|xUtjL3jHV>c!!rjRkSlj|Sf0cCM_2D93Sd!Q>q?J2WdnF&W3{E@U%uaMpIN5RSOzhp4TV<wste^~zjsxfMy*qd7g'
        '5b%k$g+bj{o~nXgtfI|b_S)i@=aqk3OoRmz$7`JHU-`Q~3)jPXl1LmrBKKe)ci79-$#j&Mzk3B1CJ13Cm|ex)Tt2c?h(kJu'
        'FK*6i0;*H|S<mJxTXwT1e+`y&29t^rPdp3t&1rSGSoFNv7}(a8X>q1E`A&mk$ZyI{dM^+NmW+2XR#*+^GV!By7>|dO>evlX'
        'GER)mJuH@l!77sMBA!9XrL88=1pKT>dn?lhqBwm_jW&0*gdv?l_Z2MTx>8ybytzDB33~762EEApD4E2dV-~@1cZWL<-bhBN'
        'qq#lnu##IZLZ>uBaw3YNtK3d)C#bW#hs8wsTc!9UQ8?)HfyZF_&-Kt$BunmW1KpZ-w)Z1Cbwy%GdfF8nC$I#gr{5ug^v0R@'
        'g@ehOhhxoLB!xFNN6Ow0;ivPd2A9Lcjmhe==l~e%!~%KMF%JTGZ1*o&oQICUlhN~gV*%V8O+kKgbyjAB;?qlp-kZ5*@LcDY'
        'S{M8H)E^_yb4{OJ7sY*Z+D<Ur*8@{sbc;UYKgO+5620xH@CrOy!$LUA&}}uNXtt!JP+zeRGdK*-Fl?<}I!%vm7LcP<%oB@>'
        'RQQTqml9^E{G6Tfj)+v^#FBqt5!y7E<Jat?52HO5dRqr^`P%S`7h3!h?n=l{K1A-fj9r3p{K?N>zXYq0hWN_}MksJKn3aH)'
        'f((u|`mq>i)fR>c%0Ia)B)-zm2UEdy@pu*Fz1<9g!&jAJWt^js4LdcJI#CnqrSG{#6=AL_!w_5<j}rz6_Cl96CfIxF8uYpQ'
        '$eD7E0<IuX@A#=%yV7`8pwDq_DA8W+rC%EazjHlA3oq|_c7Er0*umJkt*8pO3{R8m_~w9l3eID+@3;;s`F%9e5FZBV7+xYI'
        'hn(e7Dju>j0Vm!_{MDl)^RJ<(w6kXBw|m|pZF=|cIWOWIb!Jgk274QhD!@h9g1*dpRC45N_24CaKx!G#k=kij@ErB)&8KVY'
        '(p!hpnJeIV80;nCphAuiwRXYa?s`+LE%d(?CW7JP(h`n3y&URr%=4#n@e}W)AJD3Y#-K)zbI1t9ag-TI*^7~fhg)(5ud##Z'
        'Fms<Fi+K7t9kHli(wE<-%Dl-K+U@OyMvQ(B^9n?3ByuJ=FvzEIu9}7@c9-kKw3>QUW>2fg>in}ynTNQtfp~Bh-X@dT$Qflv'
        'ULs?!^q=ee@2<Nz0w56ueK;6s4gO5XG&kXgS2hziPp229xb)9REL|1X18B9lL?WP5Ha`lbl@cZ*ZwxEj?OTxe*`IEnyLc!Z'
        '5-$lY$RiZtvH9sPy<_k?G%IHZ=;w2mS|82q0aOQ@yK0ax#XqFeA0Ub;Mz^dkc(Yle%La!j<*a72wlvx()t6US+_6fkyK4B!'
        '=32I3W>{mGr^%jnq!sLh31r5x*JdVgZ97-1^2@qtKA7#Zd_p5TTV=pBQ6|Xc7rB%z4iX(JznzkCF9c2;X<yhB%8;c0bfzJF'
        'd4ex)CYc2D9r#pli@jwblf;`I`*jJ3Da^t#$e+Ha6%w0!CIvBAv_b2#3r4DoC6RA1sHaQkLEkl_jT(mjMU`j{7E*Ykbl8~q'
        '<MYnePhyd3kxn9ak%KFdvD&aOWqcMMM%sql!cnCY1Vn8e_lsG{WKnA23*P&Pio(SIqh)@P3B9rvB%K*+-fd$rb7{F?UkU-C'
        '#ISoa94B69?WWdXAJxmB3O9JgOI9Uc1(1k?LJT|(n`3t!K>UnQzW=#NFO&J&6`mJxh{)_EU?TA0hnd<;b<A?ybEZ6GD0qD;'
        '53rj9soWt_MX7MgpAQB+LNFnlXdruh4$J}R#OJyI*F<Y7=S;H_P%|`Vp<@0#tFL~y6|Hu|GRj7>^Dc;TZiYe-^5a?U0DUP`'
        'L#O?0kD)F!04nDZR%`*MC#y5jj<!sm_*k>HUP`2^K);iGIU%h~+@C{DODY<Cy0y-b1ezYdc8jABLOLDZH6d-gZ$`qjD_hND'
        'GHItTXxGpUMgQVaEj#$I;BESpHE1TwnBP2|9*0QY0qKolJLn}e3O+^>_<I>bwncO3s2Mn(L#bfab$8mE1ovtT^5CfysrUj*'
        'uF8<YlDQQMfL%JrN1FMufy+MVxG%tmu!STLoa+lu+NDvF5NjzOs#R@pwtEF<DZM}=uf^2S$)^GV1t6n{8;Tj)-pHY$p*U;p'
        '-DOQz46+)TpGW=S?|R^=H;i+V>Sl1L&Q_e+%rVAS3ZnO(KHIUgYl7d7ByIqK)ODzw2bV&$S&wcr;sl6>46loPV99sv1;dGq'
        'J;v+xdBza^{B#bKWuwE}q~NX3>y(jt$Oh+H4b;I#k4X_f5t^67<rf(mI-2a7FM$!q{w=fH$`<XO-g~BQ)Sw>Zt$X<S#;>fg'
        '>AZyaK0Buq`R=(G?vSX6N}wh9Wv=eG%ID3qvZNqTbY+X9vnrYP*J-a9`aVf2%$D6Ivu-=M<{5{oBz4=RH;<>&;lSG5<`&tD'
        'F&yEVl4i<*bncr>f5aB>D(G_SeH>eOOfY#A$-tNGc8puloQpn@)K+5+O|;&ZGY*EN&&dPYKKTyQi!w8aGsQ93usHz&z&$~b'
        'H&xo-pA~GaqdN@RfZfRJ2Wr3B$OHK;YcXf((aM#>*Z#I>L!0Lh_!Fa;9cWfUwVHqT&i=Kv-%Vm^Z7@(V$z<`WYOjKjQ~Sh@'
        '?bVc8zISsr718GhkxROH&Y5poSlBe#8?0J)sx`%rFUM?X0tgTF=M5Pab!)D<g97yy>Uo6vLJ8sgJYK_^r_Vm|Dc#e8F=MFY'
        'A#&vN+U)Am4EN;lGUpz>_U3lq?!&!aRMPwSg@o&sD(dpqcAZ!5CR@03sVUTWe_oBJ>j%tC8eYRE5yCFuP5_&WL$DN*N4!V#'
        ')zEO8I29u7DOrcrX=*+%5!xin`}g3z!Yl)Pzp24>872}d!6>%@yz8?5Y*EtH9UDNMV4f2ARzIp|5jn=Q8b>d4UM<QRfab*r'
        '+7Pl$GtJ#rD}!u+Wh`h=TnU@p++jKM_-qs~$Sn?7x446-b}pKzQ~OwJ0Cf7}eoI^{P~rh_U!Qeeh;0TCb{(7kVej`+?lD8y'
        '+I-<2eZKPFckW(m%zHX=$BsWmF@C`}hbC#(>c7oV=NDewsU|#*A*n_{T-%kJdX-#p{*NiPG4i(~xFK)a@6YS8W>@Wk9phDa'
        '>2TH#*0U*9a?pL-q)tbY2k%I-q4Qz7J`4VzaPX$)<~$YRfSecS$tHj_)RXdzcBpDu!MwWa1&*=$c522p315bd6Q@DmI0qGM'
        '050c34)S3U-{Wp5cyy!I73w#j-K7GOl94Sz#^e}7<)&@Wfx_@wQ|K{NWRp`>+>RBcyyvdw)7^}%=(m2tTE1v(Sw+l<3RiW`'
        '^Z#^;nV!_6+EfVIr3hlQ<J`%AbFl%3AWd9{puaW0*Od3~na4Z5xiHM*DY<d#`n*-IJ=NEU;7a&;1n!{85WC47%*|x9BlF~~'
        '=f5_Qn->`ptGR9@LfAnghBLtO?@I4;-~Sow9GWo#qNzFMN^_h<PiyX{jd39WNR2(IF~7`X9f!b(GpV!7XGN^iy0sLmsZsA}'
        '(nZ9Srt>6E4ict^ZWfV5H}yN$#pCe2ekLB)4l@Cb#W~<3yRm32z4wzL#9d<4yheUAMgS7oD*_zhB5tmEWN#_EBOxL4+nPK|'
        'gfrQKFl~NX#577Hd;-H1ELqG8=Y`-ay!)YT`KGe?ChofH(g?Y$GjM*LU&qGMzcSB}K*Y$CRyeHmlBmJUxQ?kcXw9M9f_VmO'
        'pFBD*PH$k3FWJ;E?!9w2zE$xCd!$<&`BCx9bdcsdhrJ`Kh&}XlR1b}W$%Bs46s;3GAR-ui_^s?6Z^L97;{mL(&5OT=6bZ!V'
        'dgvy5p1a4)JUNWBFO<nw!=^RU4&ktW*nTfv1{C~@Qh9mOhhsrRP_B7@RrXxxwu5~ux=d8Geez^^%6jI3OFl79-isn(Y0avv'
        '_6#l=@^5wzfb;L#K?4_<5+gU=Ih+=zWtb{fBh*TPLe+)IjA|r|ZWhmMHDU<1NO+pY@I`zk5>u@QKDhuoKZ|o80=i#?*y01L'
        'gG;n>R}3qQMG|*HhL8@dlb0CZIHtAx^B6`w;Aob9PJiqyY<D3vjOGDa!8ap*Yn0>pU8P50p7f)brG{kBV4GvgfZ-vt@fdj$'
        '9&*w+=qt8$<ax_(4%V<wyWZyDwJ3ttCBdNCML0_BQ@0S`ti@@iVsO&Iik^m~dqUO<rT?mw9)n6QcOr#sE4l(=q$bv{n{Ar!'
        'L1NdjEks)X?05g#iN_I@mdFsET<(rJeQ1>>JKQz=N@>=^2sP{OU(vfJ1!O{Ybe&TY^SUUy7*n`zudpK>JvNv*m{V(L2Mu>D'
        '*<{sEqH3DqA0r&H9#GilQ}(1hhcHK5_}N`sLOr7FOy&3io}{GA^)j0w`P#jyjEx}+lNYkpH2YxHH$wd;jS%Fb&S&PW4&%Vc'
        'EFjKYRH-g<VS*023}#i(*O2X|biiJoLrFLIM4=EAb2~LyB$Sq{5Ox5%8?VjHsyim3rULMzshBsJ1d#~}Ck`$073^73snwm*'
        '#^U<U5;aBasrS36TBBSfs4Ax4I|f0oifQgAbNvfgI%vajl6hDb+OLYh5-oFRD%ZbR8>9HFm!L)AK~^un*w|KbXN!~mrD0zE'
        '<k*gU<tYEX;gZx(IL{cz-T4UcFIW5om3%#xIb9Tm2ENg5riojeNwlCK`kYvd-46N<CGLcDRr@rF0UB{l9RYf|bEi{{#I<d~'
        'HV+UwojDM4_g_sxX0m#tgY>y|PkzWpev++hZuwiFdl{|<nqiV9IY~WloRDm;tJJ)La>GRzjmY6xBzY3qZ|V-dhLJP7c;L_c'
        '2yxwACS7z!FlKwbYc828wUb|_N$S$&O|f&_{G3d6&UqeHmAw_W;q$m-!_6~4ceBMJsE06YBc|+VH6nmUXTh?>{ZqLLGx>)X'
        '=nY853x%q$$<BF~Rr7P*k{!zKJ0C>Ml}*M7?jUT5^HqO^nmn45;tU%plL9sIrQY>L`85&(pkdO`36W5rS0!odIW6fwnqb_!'
        'm!^U&Y00@}xn-@=wD2(GUT*4K9z1*1MAyCGSKuEZc2Zfg;gdCc_f_mzW+T>(#8PbGfi=E4dkiyMb8W+M{ATxK+CF8Wi-M#m'
        '{UT+)i&Q0z2cb=iw{<@#+y>si<FC}#%UE=@Y;M5>$MLOvF3PLflm5-l<Tf(vut~WcdOkyNl%Q&x)~=vjIse|njZ^1e?+_@C'
        'U^-4!7srlH1mGOJBR^QJJ}EevWlin^ota$3qB17VbY+iGbM<T*TxH+AD4XL9+I1h+-^h4h>K9TJ%;wm_qcl$v3b~xRtb#_U'
        '8r>t*TEr{Sh^X)kFRA>zHy)<ov)x0zC}yRg?~gBu!O#oJ{Wy@ti3r;gE4t5Soed(2W<kq=D6u&JUOj%niw_G3;>2Et-Vq9`'
        '26H+_Jq3*-NKJC+XN+`LpeKp1I4jz4+CgpWxC9$vo#}884zw>J$#&a^cCY#smcF5=pF!hKRc)W^v~xBkz$KJSgaYKMHO+iI'
        'se{fk%8R_{4qtQ{$Stwug9!)8_%x)5ttQQfO<QVop*+%H@{8$j39EHYlioobA)PywyL--&kQg-#T+(c#>p(XZRyQG<?+J0~'
        'Rn;zTR!}^Hra&z1R2N~eJJ%~?*>f}5f12D>FfY#~mLS%sRfjK`l<;J)&2dP-e%wNVhvpe(rH)D)I;OB{saTDqaz_o5?olqA'
        '{M8?(g`=z2vr&`_q0dkdiP$-ZsAR@`$ezhQ8U=ilij4~d+x`U(Bv?hFC1B}4bzy$TeN6v{_ah^p%w{m}loDMYr+Fhkuq|yz'
        't$*18EvrDXaCKnBAJ;e)efDTdknMFMcP1VGb51K<L9@soa8G}_H*Y;pX6oa=46cCpmPd-u!S3OKZ)gancq2$xAZoY>#U^Ka'
        'Hse7BFvMf6^?}Aab$Yc8Yn!a_mSX&uCPpvI4OA{%4()eSs9fcd>tLCxvmA5dD0p;YyyaAJbg*+S^m&3PM{vFuldOe4WyG*_'
        'Cw-RGj?zQCo&%k`b|P0<a&sy<<03z~OaGq7=`^n{v;_F!CYiUp@8TUIT9lnFV#roO7FFKA8D*U75oO6KEo+kb<kGaJ=<|BP'
        'cx>vTk*JV16LvXPd;DR>ACs03qU7KYe#zVtsuA-E+EU$}7hx+pn`4yQ0PZax|L3w~k**QKPW~zO6A=6^?#0>4lP6UeENAGQ'
        'xUp4|=X^32IBb_bdVhTuo2wNEP*De2PH1{eqj~7PX6Kbn;*89bWH#{9lzw~&LQ1z?c=pE1eACjO_17>BgwkW$F$B76{mTZs'
        'mK68#MVJpdofZc}w>WlU8BfQ(IciDb;j!-umN7`seH*_%Xnqeis)vsBeVF8luRKOL?_3kxYcfuT2bH#Z8MU=AF7d>AJ-)fK'
        '?@f!@JTznZhF2S=uH0%O^@NrG#bkz5F~20U!+Y|;<g~=H!UlaUs8llahw7k-hw%Ra<!+`r'
    ),
    24: (
        'c-rmV$#NV?4h2BI`u~sCRiw<sT5`eSe&|EnkQD(uAd_tx@#~B0WccSHe;}hE-oWq;5c|zmU)M1m2f!<e3OS{$0X7JjU?t$d'
        '$awFy1+)v@Ln?sF_JXYfo94xzYLZPbDRYN0nuZ}i%tM}c$3(BF5Qp4-+UVfY!^g-|zH(7IQRPPr(r?I8_$6rMI*qDWt`tdx'
        'n28L!aQGEP50j?;PUQ}O1!C0!aPITNGsKfuca#7GP6v>hURjiTOd_%XV7I`rvteqA{WN(-tJ1MLz>f(tYT(BZC9G8I-2TZC'
        'Qo4<_6jts}3MS^IQ;C<Co^6+l=%3PU1!dw2$&!15_a5YgMm>w*L9I-u#OIo9&uoidHFcWRk&%CZeXBafuM)iksRjO-LgR?X'
        '17MR3+(H)Wn?>*|OGaKY%8Z$GE4Ag*3hRuN^qX+01uT$lSGD=Uh>bbEg{DdW|GY?>K<Tw0=<#Qz$?8)0-R*Egkh5k=vZ<}d'
        'ePNb&Da{k*dBwaSl=!=wqeP}e;Vld2cUeQ`;2@S7fwCzqfTe{HFFd^e?pC5Ieg)R|gD3A@XzDX8>jxbG>%DgUqKR(Kj7&uE'
        'jWSSv7o^^iIyWLEDwlVzwDq^M0v?C(d>+LTJV*+hINPe8jq!>>at%dR8m?|rL=F{JbT}@OVheccss(FPBRj?j0A@YOJ<`3#'
        'd6(q!mP7@il}GOZ$%_Z7In4uK-Tc-jO>uC=KsuBe+UHl~Wd=k8NkhMpG7wjga*%K^)@VE2pC_?YJe5TUn4O*!`Q91d_l(I5'
        '>zcFRy*l+9n&KajzT@%BQ6FDOIpPIi(<zP1iO|*GJbDfoeFR2}__&a&jh&z@oL6dX!oUN@SP>bNC^5XNP`RQJY4I%q@Dycw'
        'Gj9CYlstG0B2>+C%oMh;4$-JX8V8hr2;}~&*p(eCkxiEcz)!ZGY*fiqibXJ=e0)qk^_!x{2#@mUs4|10a38dLz~!SEj&$-}'
        '^3K(x{zqRd7k{%Ds)m>HMkW+*eCJdCa7bSJ3enxUN%LWDkZcc7gjv3)^jDXjEk!b8KyuwD3m2246-_{6hukqr4glU-&>O|z'
        'g|6ysqcO?YS<Lza@OLk?1N+TUfotYCJFo4yfLRAqfFPk8?Fy*_BD3*iS$_5C${k0sZmmSlZd$5#SitN6RdL=%HB(8z;$ON7'
        'Jpc@q@Bqh8d6dJZ?AYVm|H|jA8V~TO0BnmpKGCXT?K3XhE{rZBGfE3fCL-f2VT%CXe9(c>HIGES`+6kr0I=zm(~}<nJYbOq'
        '06eDv(+4nU6K2<S0kEwB051!G;RWn8OHr$pMdbl3N<<EQ1<W{5b;x5~0030}Ny_UPV5=aXj*GskzJ@lvUmT}=vmTbA4N&bM'
        '(L`=3u4WhuG^t@>QvK*T^NUlr@rDGzW7-9gG63t*ratUG(Q%hn9_0mLLBQR_!DZY95P{A4GiU}1fH|AhvIpx3FpB_|EV>BT'
        'Gfn~+c>uuk9Wc_!1CoN^AacULYe-Z1qPd|JR<p4KbKr{oFKd~?;E6Hd3Z@7w3~-DDcsKzDQ?XH56$XZG5xd0`!KJ~7(5JpR'
        '@*6~qq!9q{tOr>Kz+;5U?TmQ3s$R4xLh76~vH^G`sW>_V#s>{X>r~WD<kzUWKLcVF17g56K~&m!m<Nzm5HT<@s^75R@p->}'
        'xmo4H*om8m^6jS=LMg0MhYTxvzW)Q3EP!<WfataG-*8SL5p%T7JzL)~Z~qT-%{_Bx6>LQ83YB$O;1v%g=)K0GdQW^_-uv1p'
        ';_^rN!uOUqj0>w8dX5&mhw}BTSk#>Djf@hyF_qHeuaBoozcM3S5{)1r>a1!)fe^%RvSLy*)A}1pcm1qp){R7N!(>Kd8ebqU'
        'UpSqs5E-9%Sx=e|N)kQ7v>*8)vfisWX>)-t#ryd$lff03+I(y5x?-exA5Z$jFOm3TE|s(IYFTtyR53*jo+g(T(f=R*isq(L'
        'zAib!lgIc2>b(Oz'
    ),
}
COUNTS={19: 5098, 20: 11020, 21: 23846, 22: 52233, 23: 114796, 24: 254371}

def run():
    from argparse import ArgumentParser
    parser=ArgumentParser()
    parser.add_argument("--witness", nargs=2, type=int, metavar=("LEAVES","SHAPE"),
                        help="Print one explicit defining character set and its tree")
    arg=parser.parse_args()
    for n in sorted(DATA):
        if arg.witness and arg.witness[0]!=n:
            continue
        count=0
        b=zlib.decompress(base64.b85decode(DATA[n]))
        from itertools import zip_longest
        for i,(T,trial) in enumerate(zip_longest(topologies(n-2),unpack(b))):
            assert T is not None and trial is not None
            if arg.witness and arg.witness[1]!=i:
                continue
            L,edges=graph(T)
            color=color_at(n,edges,i,trial)
            C=characters(n,T,color)
            assert unique(n,C), (n,i)
            count+=1
            if arg.witness:
                attach=[]
                x=0
                for v,a in enumerate(L):
                    for _ in range(3-len(a)):
                        attach.append([v,len(L)+x])
                        x+=1
                data={
                    "leaves":list(range(len(L),len(L)+n)),
                    "edges":edges+attach,
                    "characters":[[[len(L)+j for j in range(n) if s>>j&1]
                                   for s in groups] for groups in C],
                }
                print(json.dumps(data))
                return
        assert count==COUNTS[n], (n,count)
        print(f"{n} leaves: {count} shapes, all certificates verified",flush=True)
    assert not arg.witness, "Unknown witness"
    limit=str(max(DATA))
    print(json.dumps({"interval":[limit,limit]}))

if __name__=="__main__":
    run()
