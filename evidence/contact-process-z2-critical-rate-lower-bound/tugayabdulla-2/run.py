r"""Certified lower bound lambda_c(Z^2) >= lambda* for the contact process on Z^2.

Exact rational (integer) verification of a Farkas-type dual certificate for the
invariant-measure linear program of Cho (arXiv:2505.13609, Sec. 2.4, 2.6), see README.md.

Proof outline.  Suppose lambda* > lambda_c.  Then the upper invariant measure nu exists,
is invariant under translations and the symmetries of the square (D4), and has
rho = nu(eta_0 = 1) > 0.  For finite nonempty A in Z^2 put x_A = nu(eta = 1 on A) / rho.
Then x_{0} = 1 and 0 <= x_A <= 1 (A contains a site, translation invariance), and x_A
depends only on the class of A under translations and D4.  Moreover
 (E)  for every finite nonempty A (f_A = prod_{i in A} eta_i, nu(L f_A) = 0):
      -|A| x_A + lambda * sum_{a in A} sum_{b ~ a} ( x_{(A\{a}) u {b}} - x_{A u {b}} ) = 0
 (P)  for every finite window W and pattern U (nonempty) in W:
      nu(eta = 1 on U, eta = 0 on W\U) / rho
        = sum_{U <= B <= W} (-1)^{|B\U|} x_B >= 0.
The certificate gives integers y_A (any sign) and z_{W,U} >= 0.  The program computes the
exact integer combination  S = sum_A y_A * q*(E_A) - sum_{W,U} z_{W,U} * q*(P_{W,U}),
a linear form sum_K s_K x_K over symmetry classes K (with lambda* = p/q).
By (E) and (P), S <= 0 for the true x.  But using x_{0} = 1 and 0 <= x_K <= 1,
S >= s_{0} - sum_{K != {0}} max(0, -s_K).  If this is > 0 we have a contradiction,
so lambda_c >= lambda*.  The program checks exactly this, in integer arithmetic.

Upper end of the printed interval: lambda_c(Z^2) <= lambda_c(Z) <= 2
(monotonicity in the graph, Z subset Z^2; Holley-Liggett 1978 / Liggett 1985, Ch. VI).
"""
import json, zlib, base64
from fractions import Fraction

CERT = (
'c-pPKyOJfnlBM@9N6upwxC5h8qcHkdYgDN4Viab~Xnc3BZvl?XKliT6s<!E#Io<6Q89M?2_;va6|My@2>%acXzy53aALZk}=Ks<D'
'_3^L&>tFw+&h+uG|NCG6CFS;f{OiB}@BhdD_J98O|L0%-<-h&6|Mq-5|M8*!O#aWT|4f!7OOhqol59z~<lkJR|M{Q)^Yn{9e?E%;'
'v%bAm^1mkk>u;Xn&u{X4{QG~(ll)J)N&XMr<zN4czl-nnA9^}{vbolJ`mDKUuKfBt|M4-V{;RE;^^JRZ{_*d+;YVrdDdWkht@)(%'
'?eF8Nf9I?pc-ow`<ea|VX1`orqdlYR-)5`1yxeAgjDNS1pQoqR+Uld!f82)OX}ryop1ShV<G$P`@7q+a8#%8wN-ycnulb={8!eTb'
'dYv_``u5%8(eg}LKf6X*y^is1o#HkBolC7xDrx3bO8NCIxmYjI$C$a7p*y}`leo60vD(sGk6O#GFXgpz%CmMpdRosj-dy{+1gX_k'
'Q_p?0p<DlE1@0TB`e;KGZ5Mr_r@#FK`?zZJtdW|wg#KWp{KMVz{&G*QW6eBA&F#nMx$mL1u6>nRYX8R%<^9j;X(>%@nf2(2UOwL0'
'HrjZ-R;}|$dbu}mwzv8-pQmbHmC|yVzj(%dORZ4Vp6>dC)$-eY827E~(bitt5Nq|{uhn_nq~+DwoqWDIz8$&yxLQ%&a_G=>t<l?k'
'8+X)x8I@(4xs+dRoPFDso32V)t!F*?H{1O4Y3r1dNYW)^t@fK;`MJ>AJFSeYv)SI9_1C>{eyKfA8YSsh-kj5XcJZ^ckC(pq)HWX9'
'6wT*lrR&H`Io6R!p1=HnUcH=K?^*Y&PtN(52g6!5OVO>Q{kY~>zc|ikU+7*{drtR$w{HL37kR(iQ&6){m)2ds+@Dq}Ql_&kJ<ikW'
'uV2sFs!nNTR8`6Ko1u7p5U<{lnr=lup?59q&4PUHr&_h2^dvLuOpV{1seALOr_fH)7kv8qjY7Q3qT{NE(U<Hk=lP>D`qT<C6KU#a'
'uwTDCKVD58UD*@u+WGY7<v@O2%~e(_H4WL6GW!pw!H+SeaH_OPla5RMmxuGqKF||mPrLqmjNe$7F9$B^QXNv+-jV+3z#SE%@1R{I'
'L-Ld#bb-GeHnMAr7A@A3et7$HUWc^pC_1y_dGa4U8-J)%Af5KKE;TadFIVj!i=elWww_)8Re#iMpZl?LLbXk#tLAT4`|GaMGUPOd'
'?60(G`a^qnHI96d)@6<|$N2p5>+bjIm4Scc0uCwn(tkKEexEY6HLK30j8_}K(R`nOA#I}N&Qd*fls`IP$^MEotZYNlNqGAfubZLB'
'MHsnByJ+eDXs!K2a>=?+kak4+@yy*nn?-twQzw_F{lzER&pPBP;L^(a&Yza?oF+NiPm?2D>iSX5-ape;kSUg4k*oOQ_r2Rs+d>LO'
'PHlVYAF9Mp=T4r7PNQD1{n=`6S4{4|RPd;Mj6Xca*GLq3Z+(u3efEc+{Zkw2&t$_;ZsV`c*;lQlH7@1Rqp!C<<o&V17MnV7sKy_x'
'nf-wzmq8|2-m7f(kIvtxO=G9XXVrOozG<EO)+i{*lakhBy$vIN^;iEcI&zBt^qBIEpFecP;;*HhGJo42`M~Q(+y3dtbRC^0e?akI'
'|C`<E71co>Mb6bssf<5V<DXi&71^gbSDrcl^={dAWOeCf>Dvd#@UPC+=Qff?Olj!T=3M_1n>KEQ^O^~MWGDWqFAHyrZB;BfQ`IBC'
'+ZAP}5>UHcW<lR_v~Rchj1Oflnp`Xb8AW7o?-m!gg%6GbA^!Zu3+|sUT7e>cBSowm|MIR*63B2Ve$@Z#3Vwcb*UzY3Pg><9J#v})'
'eEViM(yS=1l%>>LPrrG)8`8@ARs2Z^CQp9-_&E26q{sEWMknR)4`1?pGaV)c1(^f#F0w4=V+^t-@=E2w_BRTm>_mvxtR*)4s^you'
'oNM)Ca#m!srFwqjBl?q7k{j|+6g7-rDW`bQ@+gee{!70zL|^_u=UbsjlgpWYVN}oaK1F_l&NJDNU*Gx5Vx+8qPwyv{{H*-LvwZ%Y'
'zHgJlAWQT5k;{pJ^?Gwwd~7)*{g=Ck`*p2|)TKP@u9NwTXtHb%MRA!z_Oz;8mHES-EIWsR<*!mv&v@%imz(&KJ3@}I%c~u~%yxYJ'
'0|i=IiKoaL#_j&i&F>Kza=M$8fc~&NKmJ7gnIb^BWZH)cx__M#<9+MI+@(kUL+kT5%Hwl;C9SAJMY%S!{Nyj3C2dkpxNVBo#~<kX'
'bC6MgQ|^NH{@Vmx`JRBwWe0Ut?_Sa$t=7&qu3T$oOX&pvkul-<ru;4aUPgb+Km4)#U6;-gzM7QgH@j2q&grf-E&C+zo~YXEnmUL>'
'+FZWdd`;b*tI~Xk@DxbQ{>#<h*ZQDH(W9O6ueRsDR0}L8yvgz`IcL9p`|})wtXNJCQ}aKxw%-_^VCr<}FxA)l)swxJr6q_YHTz8g'
'm3ymySLy1hm{<x{r{?YI-Q0C)RY#=hZnHjb6tQnu$k3x0wBB!gysdEdBWnLC^pYW#gOuKVlh5Z=aI3gbo}2=OK7aFJuKJJ}QYe`0'
'JipC~pKYPv&vIP!Ayfb5>-&SFZ%NHnQdqw{Vt(2xKS(|}-+av9?2XT-mD*Csr6-x~H=etnBTbo3Srsi`SwAer-qqwsielX{epZbB'
'3mI|gX&FYs#~(LryoHV+LA!K=f~#-m^i%KX-?MDjRFE=$z2Ua5!C)-eBP~sRduFc-D7{}uZ>BnaT9dTXaT(KsT6z10>ZfXzA)k29'
'l`_W<A9Lq$<fyDkVmQ_M!^3P}p^}bU3cpqvf3(~?8IwpVbcICe*XfIWdZZq8Z)$Tj|I#t@?rMod^+=9Sf1?k+RB{G|L3zt^Bg-$n'
'sCr6Ox*C1mep`OJ8<7gmTGBbFl;36t&L8Meo_+M@FT<tRm%t`eIY@G``*`aG#}7>TqCR@0wSKd2J|9RvNs_IQ%TU*ET(!?XAi+$@'
'LOQYjs5|avc%*Kz=<-iz`;9~WdB#^J7T4R%Jb&D!@n`bI2yt{E(l5(PuP;?fk)9n24r=~WeR4OL{!HGtcFg=<gsoq~qeZ>6vUlH`'
'<Iig|Zu#5?`WLRijh-Iew~#8%WsM&e>4a$tY5J58H}Ws7#6SLm+`^Pwq|l=N+2MC|S`;Jb^efnU)-SDWI<BGowWK(2v|q<hKA)>q'
'St2<p=_&Jv!@plw`ydr5J1x`OvS9vla*7-<ZBAMH@|$|^bzl;y+)gU;rMQt_-0gbO``Tb~d=%2=`A4VU5rAH}wUx9)&-%^Qxxa(9'
'kSj9vSS|e!2h>wT(QA+}`)5Vx*Js+*(I#gK5Q09-_#x)p+EQ*oP6{=s-2J#)?~z`;;VWsGSO4Kif6?VqY=vO8{LTw`|6>0pz$ui{'
'>+>y_QC~{(LnkUVPF4Diw{UNrhXVnbfhYgYXNW&2>=kXCi9`LP=MaC@i~J338LB2f?3l8xYLo9p-sx>vQGW66(hLf?w95I<KBv8j'
'N;Npkqt`L$f9Orz_flZ1v!E^XQx$3N>n@$FxM1{m<$_lQ1MEYN(WFvP+Ve-@V-1{u%p$OiKMRU&b+RJwjL$ot^+y>P{%RCikur!H'
'(w}+|clUMqWI7gv9nbS)ynmgpiaA}6Vw{wJOk3S^`?Mi#nyJODKa9k`cp35pacpG*`;YmoyEaLuOG+uFXZ_)Z{POAb6{{X~{HdDx'
'^2b^sg_VlbMrrA<9EkWdLt)$KPoWm@KC>2iFkVr{fZSvrKcrI1sr4#)Bsxg5)<4Q_?BuIr*}iZ_%FMrbq#6jQwZ<g*{_Ww*cN3lz'
')>HsB=^Yf~pR41i?~1~;6PC`_FFlF!54-$;;_Gr0+Ni%Y%U=%t8Xd<}uK)W)UVi&v3Kmw^%IJ@K`$6;9<BP}<;nC{qKcp}BbG43Y'
'ptO_5A6ezHGnpBLmt4a%{>Wg|UA>y?$%@2lu78xhccw?yT&L~P+39~{WOwp$Io4hy%N_ltk=+5PmVy|UdU#(yEVd0AnNV$CxhCJ?'
'ocZk^B)}}-3rL~-nVmiPP<@-c8mfFfe`Gq##!+PXK-zNh!rNaM!Qwg>8)Mb1oiTpQrQW~N3DTjUy!)&l)73XII<wKEOJBPEMPhV+'
'wl0T4u`b25@zax9JCF{Ou3EBiDgDu_ZS{)-E2Ws{d&jc;B6?TYH)OW;oPGXS<hn<NjOrvES@ZK32H3?S+1{y0gVO8sqwfBEKON03'
'FL?Goo*ye8*T0wp45vQ(yV}{W&C%Z2qmEfioh|k9hv(rlzo?k85$2@+N4n%|!nY}Asib{t{d-I5vroxzt~PMse`zp2jn}`WSU`^@'
'9gy{NRCzyTk}E3TS7)j}zl|5a{+O1<^>UqvZ`GXqn=Pkp)6*iaQ-1sy&r79m4W0cAvN87`LzK^Sa@U__g2?AjL&E!$@=*!srEKJ@'
'{9(}YnW2|2-5*7w(ml@~7Lvbef-!*r>#Y1;*mw0Ls9OE8BB5_}{ra{dD!o`J%d}^<@n`FMfCdzMq<==LE&mt^-oKOUr(G~J7_{{l'
'YrD0186_(?l(GBMIPXgdZ^#+f)2?UzRoM3BmGuCGnQP|$S5>y_+*FjB95vl3|Ir<`C-rokWs<LL{lyR4#~F{*3BKeX{^I9uq`18l'
'sL7<|{MYY$(zC#^2Cn<_ho1XQXgzgEr^&nR^RF!Tji$zGvvzIL-@{g3Ptj*QroeG@?V8#D;v|=^T8Na9)cIKdnYijxBh^HHOSa{C'
'lc=v>W0?j-qj5&sPu5@;L)$~s(CW3%_M3v@wKuxAR#o9xlbZV@ZSKuPmxXlGAeZ?^3fY!JAHOPo(8;ZTliA*ycu}+>Z{L1giZ2J|'
'Q7Ey<@|2SQ$ejB1bUsU^C_Deq#C;8|48G505LTuiqsp71s73A{Cwt`i7Y@>?T6SAU1tjecOF3WM90glN%cF3A{U_X<x;=>`=R-c)'
'lp*;sVI8|K>kMT5S$=A(f8k2(#B###mBXy4ul$8musu7l%q(^3E&sJ?-oOGWg4771bNZ{)*XI|PPNtwQbCCYZcmJ#rDoiZ;Xo~uu'
'{#U-(J(C>aNlK>I^`BH~dkc1~x%|3W-=oyZkFSH1|9~2h)4l!^?)K-iWGVWT$!Dh2|I@1assn9MQeu6edj8|%U;mYcPyJ>4$dsZN'
'INN>uK0g#1Ig%#MEc@q1`$%hz1O#R7-=2e%wbZD>qT=M!^Rebfro&4+Ybua$`$`#!5BFsaMd<W8^drt6Iiq66&^=};M_d$>>&6mE'
'jh&ZHdIstO)qR&+R*H^oHuSDl+A@z=&r10z%a0r*Zcra%I;0Tucx1)b7Pp~~*0au12jjDaJ$>lcbvCHxo`)Sn4@)b6em0LIT<OC>'
'1i97astv+{cSrk3Qq-5%el2MT-Q-C$Uu0s>^Bq&cM#{O!K+>Ll4?X(_LA#z*dL^|ZEn0**63B<vYwky?Z#)y77xKq)tw-8F<XtL^'
'm*f4M50T3xm!pub(y5WplT|&L{#wRu*h6SX+&*-uNXBH6>gU&L|LAhD(R&J`p1orF(o{VX?Jt=Oz>!wgaweWw;nIGx($)uHQ2KIm'
'N++?|zwE?(Huo$t)8J&ZXlws*Ww~r-XsnoL|LaK=0yf2tbQB-ia2vApN+y-Og`JI{f1>W8WjL4Wb8Gu(nP@QDFC;A>e>3Z@lnHY^'
'A&d4r5IQiEb8emYe6&Y@?=O&9fVJ<S)%cKW0tn&(NxOxW(?zI)3$1(Xh0;;e-k6yjNEw`<BhDWSjRa=t$)z1>byo^0nyhWN_lEYv'
'2T(1!P1=0g<{|DM3L2|^0Tj{Mi+X+Sdfh`Onz;Vlc<A)gxa}26`3PT6zRoc<{@u4z0J9wN<de$=8&a2^bM;&=N~W#M{?aE%dC8|L'
'XU&#gLh+3L!3QPpm+0EIfOdN~I(RRo?8VkKbe|H9Y^j!^v$R@(8lOU;)`zp+T7^kCd!$Rpe+`sMDf1|VK6Rv}3bZ_0nmN*umJd37'
'!FI~U$VXT|^uO!GJc|(U+*UhB9|cfye^~k>MSV2XZzk`0eoXqq^>i)UpauI#c`&{=!0K`~wA|GXvPUEy3!Ud7Zk&GkAc~8!e(^~4'
'g|gnQtl|y3j(B{~(?zOOCpw*5B=jIrfwre&l(Xv6Gc@<=Kx<#=37>w%T4C+VL@`&c!~URB90oqpG+l6{&JSiZsm|b%?riPcA!}P}'
'pUUz}&y^?cpl#jI9|OGOc@OEqu9vFP#Fd`PEiI@rfSXIY{5eZJr13~{6qpO-OZNSh1~yLd0mVUL$Mb7a4=*27_tU3SG`(m-=)D}%'
'm(cu*)@4OYJ?BkdQd^bnqivRUI3;P9Ny0H}AQyWqj+EPrkx?8+Jce0>C4eTZBVTk$Eq4FXqSv!%10yKAA*-w(>^+@d9EtO(-3@~1'
'NoQwC<LT~FlTs&ALiO%|Q80y*Z>rr`kE+#DesG=iypAs?<%p$Nfy`GOV(iY5YN6#K$;KrP)Qo$`W?^0FLC~3QarOG3!<7}$v!BP9'
'yeN^4v<Lv>^O7@vn14YQgF-+FadCY}Atc?4N3Y1$`e1YF=Q=&@N44m~V>R?G3z62{NmDzCB$UH=5J5-03|7~bg(A<n$C9q6d^zwS'
'o(%v+oW8g`<=jE4Y@p=b>!j@%x2Q4-+KCv@-tN9z4F`uM)_TS=ul|9uYMdv1omix0eTr$3ZPjlczf0bfHg`7LLBaVx;>^}Voh9tp'
'*&h?PgM|E|5Z}O(9{H>5Cmr@ddx(raNROG<5o_rlofB;?MWQXlQX9O+u%oKeb#5ZH!Kyz*fuF9DlnpPVqotFa^gqWDH(q_pl*<=5'
'FPP-INKNYH4Ak#&2N^9`MKF*$8Et=9UHBpUA@2h3Ovk7mG2d#?O9u$?{F*cm&~WKg;8Ei^k~-F}Yaw-n%|)*(u&ie*N|(Wvfr&~G'
'ldSkP9IHt?B`wY6oMk=d>)T0rDa@38um?1b*Q+b+n#kQ~bSsY4j=a262eP@kyvXmSOF=IgzgXHo)Iq$BbYrFxq*Ex3S4Z4@ywe8L'
'ZsMY2Nx#}!j;q&KZBWj|6;DmNM!%;gYG*;JR$A_{J_@+QuvQAMKkQ3L>Ea+CVf`>(4eSP0r}NAeKU(LWHpdeF$dm^q4^pZ}CP=FA'
's90$m#j^lM<t#K-<cL|-q%$JRGUhzd%xvY&sh_y31QUvX9^EUxOyhLwPdS+`I2`eK-84-LC;L;d(VU~RMdk7O#=xx0apNYwD8*<!'
'*V2n01)-DuLGOdko1DRQTmsqa56~jynpb<`1Wt@D9U59rnk~<hp+$B6H_BZG`TU^tW!B!u6KwoKh#N2hz3*dvcZ40SQO5&-BZr?V'
'9c%Oo7(HDccaZv$?@Tfq+*ZC9E40!_lC!KMTiP+FIt=V2?FyaOn!`bwI6YLEN_Ud<tf=k_ER+2&lY@t!jyw^&(QYLpzSGc1i5T$M'
'pEX-JLkm?03K>P7<4S#0>F{j85MazLmeYPe>d}-7&9xGJIz#HG=eV@v06>)lUCTIMO1{8{Q!{|rwGYRUPW|NKVCvE`<IXbm_-+dX'
'-#ky2i8IQ8h(r-@J07V1^25M2PIh163N5@Q_8J)weS@Q><ez<1Q#nZ8QK~x9FClwg=Thk-`g?E(GrTEBs+cAl2%qQK#;e$;&~AqD'
'A@vrQ%GaE%qFuCOcVuq#ThjD{hFaOMvuZVc(TL^9c9^4^wl$AgmFIhdzj|CbX%Q65gF6>kJfs~ZMj}dQT=DLCFDVM`J)(2jvenON'
'UW8h*KKkr3$_LJXIDe4In;Ya1pI&<6CFs{y)R!v|U=hlVxUXUqQo}W!E<MRO;tgIWc|SUSsh(>II0wJ4s9MhQ(V21%KS;d7GBb8('
'<B{trhITZ~GjPS66_QSnmm$^P$bPmf)^ZH=$6&{$8aE#wVEwe9TB>$5z5D|5B~l0gLO}Oz@gOynDaxCM;Do=6I7$z{VC|?auAPLV'
'=q9;JI=CTL)F+=AEkp=@(nE>2!DUR>HZ5YS3XnZfRya!}Wd(hXl(hSr#(6pEC6@-#2r@56)#z+Wm&%~?$d%5aEta}c2ricZBzlXl'
'B8RO}Hq%o{r$oYF5qrwg>gg(8<#CwPg9b8fj81+}$8rL|$41h!EdQs^NNFYfB{-32K!3^=cS0l`QSy36gP_-V8+vF^o$H|Q6*BQj'
'<Z{?aB{}ht3~!N1lvyr2$2U+_Fy$;>aP0IS(fUA5$U8TVDv^_es3)6xDyLISe8^l$2T%eee>IO7KY@Zev@A2E1c=&sptI!Hdu5Pz'
'+zrQ(bI0EZhki{@L?lqXDhMZuK5VmocfXVN3lW3#MkU|6f5<s9`4CdGxPJ9u3zLH?IoglWgyTpno@oY=Tz0p9a&}5Slok{W+J1i-'
'c_{)oYS5iqBO}#=;#z12=*T}IU5<HSZ6j^g_X`xK*dR^N7Q^BkDPhTQf()915*Ifpyy)OA5$a1S#mE1lU8;x4^9T!?PjXp-GD4`('
'RNic*3p$^7P-IFBp#4deWu5|vB2)c1Jur|>olB)HwDagI>2$xJ<_sPG<_z!xzFSX%n53q@p#8kHMo3A}IsfVowY>-Ju3#s2%`Bvu'
'QzmmaafgqLfbZcEYPz4R5_n4QG+ONQRvrodvX{Rn>m|Fab=F(UGS4H`YXP?c9)A3k<V=)lyR@_L8FqAoe31HD5V%1=(a%i=X8|-f'
'n9teIUTk<q+H^W2L`gk<Ql3#E?=&eG*L*IP`q1{4r70-u(a$fg!p4`{;DfZ-49;kgKao<(>7HoWn2+V+|HK;Z#q6ZX8_7bvbYk5j'
'PCk>#c~JWLjyQjAllmN)Z|nY}meY}Gql4b(tmm{JtK&Avf6@_crsfLqAdx!2U#IOuOQ;}0!T5wi1#r%JD%^e@28cG$A7>dlp0#7<'
'VY7LTN+(+a;zrv*FC331oB2)E$$LXxkdlF!COzlDWTz;fK7$Xv3G|S1Du%%=`*3Wrtc<i0sZBk!9{aoppR=;B_3>r8<0f-p=k<o&'
'AL+c_a=wl%8BMi$A7Y(q*61O}D!*yvBdvTOD!bZne588h4Q&RoTZ8nb$4$tdW`a}Do+UK5zLWHzJZ1SBeH`6K5{|7_jm6t#LZsSk'
'@(-lqv>l%F7^#|XO;Lf)L5VB%@g$*<75mZSw#(_rfv1hx+|o>53)QKkM6cMnm{6M2g$5*EInvCRvhPss4<2#(&|T#pfr~#HWuPes'
'T_@SSrswpMvBM*m^^_mg$9ZIFN*5dk2;aVAX~Y=_9)U5rlk>zC-`wq>V3dwpBju+J->75Jy_=4~lwyS(1_Sf#>IuS$)q|`c!)4my'
'7K+?ugn+#Pb(rTCjcgnIpoS={qg@B(kL8|7f}<xEzY)PcbQ*Qar01D?{<Ma1B^km821^BahXXY2oB+`Ya8bI<jz%E(M+<^~?scuR'
'D<+O`B1&4$<)$MgE!S|ufLNCl;zbT<!8}Kr=KLbwF`G~hNdss)j#zF1u<okWC@|G+v9xTWlUdFujhkyP>2`ayg<<i~PMj?rdB&2G'
'I)sR;wt2*bvJT*Q8o1AjXpt4z44TNKy`FK*s7}!bIX1w~L($qfCODyApS$Pd`dG1JgcKS`v7Xk7hm%Q=uJ{_Iwo1qcE+&00+OEw`'
'g`Sz+l<l#4+Yz91=m~*!s<v?<-9fT#rJR9wZ4p%i3RU{`x<y)G{T$DpsW@%womM$c+Cb9pyZR;BWDzrNoc2Hnm$U&%Zhbc^;{3rk'
'z%wGT*7t8Hlm=u>|9svT;qHO?F9eS1P-H!Jpy<<}lg=sFY!5IIt+T-)Aw5z(jn;}>HR`2qDbccA0{Rd7oJU45XYN$`$<Gq%Lw%SW'
'kA%(h#8V}_c|}1AcR-Au=fYc*l0+3sg^u%F*|n&ar5IcgJ5rq`bOeVcZ+nikU{~zok9D3^77tdAZnWr(=aLuN<Yf@PKfA7+Ni|E;'
'kTRFf&F9a_*6RRu_dl<;7g_;}4kCCoRMk9}YKyJ{7~QEgd&@{CUL4iXhmCuFYVyA5E~*Z@HytUJ484BV(OFMiI!UQeYKG?cJisD2'
'p@=bnP{b3EWQH?M4>o#SNoig-u#;NYYbrgDrvx3W;`;47Im_TMpCCKKNp_^!VZ@}NMvhfnOX*mF8<5zV_v7c{Pg`ML8_xj)A;vX;'
'4Nb>#tRt&<;_M-o?0l<SUDqI3k*l}6A(7%+lTjl7d)@%;U4RolRE@@2Km}%BE<G|bgq6mO2Mt{hogxXsX@#V{w$V;V<(E6hs4Y{^'
'tCAgr3y^T9?9?98^>V}uff3YyDBSpbCBNzd?M8wd_}KE)!8+<jCmI(cn^j;xrVJke2$p~{$dTzK73Sk7mvUtCLSK~-zFs9lQMmS`'
'z4BTL98+05#i{wMM#Y>OG%@JHIFDJeD|ocpFBGUligA;VkLKAJ6$z=3kaCfVFp1KUk_#{o0L{<iC_>y7y3&ZLS_}2)Y-D1iUOm%@'
'N~L8WHGsZ&9Vym_7654GHtqrGdiiwHZy(T$vHEL+gtF`NmAa9%MeXrR#dcUqC$EiO$@IW~_~GpWZOzrFx^cSTAluCtnHq_9h+G4H'
'e(ujMf08I~K=(lc@(863iLoJnqDSaR`v%)XUiYN)n7HH$e#vd?;p3*{ng+Sjl;&A_J@Lz9c4`d`drLB+mvdzybR<JeG}_|QjMil{'
'X|JSn5<6vv$Nd>Imr+AX?Xys7LZh6AQkWpSDQoS#&6eQ+AtPu#CQNqt^*Zu5G}IB`X)Bzcnd{}i<AKvc-vA#UeLWtsbTZfEk7qv@'
'%4uyBe;{Tp`-a;Mg@2j~?fF7_IP&&7@}KKA2zkE$a&_fr7?!X(J+uA6PF9|7{(gnp@}vp?58(<QDFJXM@u;;6<J}0@v=6k#+c(el'
'8p&_!E6mM4hHPP{^m)jA9rZo%vj|V?afj9sCoCNuE`_Ap5#oEvLP*OjO1wu}Faku3P=K7rC$C8A>Y@KIma`KJOLKO3EPLFv^RyjT'
'BR}V>4HAu@2owS8iT4Sl8doSqfYsQCVB$)DJ1z3U(Wr}@VW~%%%a_$|!|x<jb+m_mL0<_%e~>EsuSvas-)*GW!O2UdNOR=<G>d@d'
'`-RR2b(5NcSJ=W@e9W~wCb->kq#f`G*a{LV=kF`!ASMmaP!JcsZs5g^k+syTR~Ye*u)MjjQ4B&k&b(0v*|}%g+h)S+G3z|ifhxlf'
'hebE;IZ^w~4BQknj&wmO1R<&Ee$K=9^jRS}rbM3m>((X%OmU4wa_{Gdz|nmBkR*E3L$uLg&OVO`o@=<)*y$-fLah<}R}FOF*)9t+'
'QYkPEwD@r?*Lt%`tGyUT86<SvA|EVQ^Y}!MwKKk|8|_y(!H>&$^#9Tuu<q6C^|VSWOQ}4R`8#CyIi%na2Y{!!%6Tu^W<QKfFri4l'
'zehk`VW83jUWb)TFnxN@a_upP*G++ldKAYtNAv-zoA|AhPFtzRo$-Y!ewi?^U4LE{sM7td<pl#3zlbg*Y9J=~{6VTVoZV$55dnqd'
'$@v$m4DD=M4#ws=mbFj-+2Y0Ps~MD#+G;1OrGEiU5OQjBxSuAC31KHqr=?=7K+5-8eJWW!ecO3MhzAeQmG=bwR!>*HT>c@k2&2rA'
'Hscy$ngXF#;<X!QzQdS`dtR@&I>io+hgPG+3mW>P1p*&ddhD3KUIH;lQs1nbPS!VNC|Um?xo-`d`nZ2TUN4>LjjZATWQd$e2ZwaH'
'^q?(^qZXfnBJM*GN3K_oh2hMg`F!Nh-zS{0@I8*#CE<Aeyp9hQ0>EnUlpG7F+rHTPMAVoV2BNPEA}^#Ea?^6)Kz?5QW-}2@LU)(x'
'E9+rnlEX>ra)rdxQ{ycX8J>a900^r^?3pmBAor;N*BiaAm&HwGyjcdDhHn~9(swJ?@HAPBMIUusN|XuN8I2mxeTUv&cTpM!*Ws(l'
'-bB8EW*~~wIL1$SwGxs#*f~+Kjd5RXM5<_{*?W$a0rm9|&hX*Fk)s;{?Mt^(>34q<)^?}76RI`z2)JlY*a8z%+I_V7;jgAGA>Z*n'
'o3=wHhx=%WLe*-abtY-MXuy{8%>u9?WGNq_&3>hCLR;x>!!AgXxA-jst-wR$N<<pN*ld(P@3Efy_b7Ys1kC4*gu|z~DG`KAQN7q8'
'35S(3iH!CoVX<VuL0S;V9b1tNFrbPxp?JR1P6Zks7Bp5oS5D)_EW-=^B}6Ha@Q|}WEJ$%^Ug3DNMYT}G!mudo9acO+<xn<Ce&l~w'
'NU3l=>;w6I@o_Ve-vnHMFC2>4p*UGRjM;NiaLAhxrUgb?5_XYzq2OLKGaaOe=Djy67w9f|hV;1-@-#DOicHKJo*~Ey@OJ~iaJt`Z'
'Y*4M%Oy7RQtALg9_mwq=$1}bX8wz;OlK)GN^<M8F9z^QYehuX*uNF%IV?f8dI#L4zyK&lM+&5ofE!k#7Cj<l`@3=fLmrdAJ+Pw>b'
'CX<9Rb@MIMvl2g(WiQXEnOls9BwY)RM^^PX-((7@;7G?Cn@~%L%Lm>j`Ud1gNL`$QRHg#`kI!D517sjf0a9P?qkwLzM5xp-*A)X-'
'HV$dA%|a6us>ZK+w<Pki@PX%3rLeG23oQKWX#lshg0xsfgr@KgaU&H-><*?j-W)v6pejdH5WzcjbDO;B&E0Q~uMijjoSGD0!<8$q'
'aSB;udMtST#PFhcIQdmOozqAn$BSe)pDeN`TK{`nAR}^enUivJqLiSuALWL)h4J1&c8Q7_n<IrCERN)9{p`ywLWmuI_QnXTb{|bq'
'dmjLQ87b56?@38~&k&H&`d}&(&Op<K=^=h~Jml%or!jR=iL@XPA8+PrEgQ*B3frzB0xDd08E^u-sn;m%M8Hd>(GD98FO`K2aVJVl'
'CWM^xzFnR6%0TWdsvz-tL|f9#ovdq5PyA>DKG#Vy?rAt7rv5kvkQ2Fsk&i7DpNS30){M`kBX|e)nW<Ji_a{l*S7_0Ibw6R+6^7Ab'
'0TnNb{@z+TEEB6U(5l??&}dWvjzky|L6yW4xGErAhOpeHUR1)DJ4kSEkJwdHsfP#h|9(FhJt6cu1Gwtt^RyAnOFn1;qFfZ>Zpbn$'
'3{G=|c+ge>1u<E@`!RtIF+;3CtTV4-!VQ*nsZJk!Dv9Af8=Df+`tgK=^G0_M%prGA;x!NW_}v~7?n)sd)iwe9EC;LIdw^L1v_khw'
'yY66dO$d$0RK2I&uY)CcOlZx}trc!h0i2`_UnmpoRu@ajodag6ruHuPY9OR=m+(lR_XbutI1V7V?l-2!OiY=X1sGX+xvGFY8i+2&'
'4aH}mUuIafNQ+&i2bPKO0K6gS*$}&IWmG41h*)l!9yv|0kTO~)gzbwkw(z3-Z3@Mf%IBrz)qx<mtkULvie;EBUpAMM_XK=L(+Z^D'
'@;bxOsC1@~76RqDiB>G_RQt%Gfs||a79f$Sw@h|qgi1Qfl>2ndWfn<79<g+9#|uR5q${jIC>jUUNvROO@z}JD$tz)2=^8#l@}d+&'
'imSCDbdW38m1^(}J4vd4#!D@P?cH6`Vg$3=pX1(jykw~{E#whorfHY&DJ)yXH~a4MlE2TW5|E!Q*DJ0@D(RmX%NK4dDST~J;9H5r'
'WUP8KsE1NHRlsmkWfkqGXX5A6X=L$uvyxz&6<y$0jO#st3*z9BwZM$T8`716aUKLMy@gk=$d{C7_qeXy?~7AOW4BFsvUBJGnM{Q^'
'^w*Gne<FvX*9N5|%SLB^E>~=<m|S>%c3x@zFjeouAdQHaD=Df<GO6;CS1PBJJWeCYmO=&S4FI!GdQEbaawVl@i3TkWL{yYWQM~zx'
'_8Z6JS)Msk7qT1VYNfI}ZCOt|@_J*wD*+AJvkb=QZrYszOF))sn%Pn+E>!y;th)ly$PiIp8L-m;)=f88((LZh21U?$I%X_?tvdmW'
'|1fl)US7I%L!8V2LC0l^jJu@T9i*Z__mch&aVJ@VzUZJ@ub4z;;jNv{Iq%pg=u#)?MsLih2sfb5l-_`(JR5$7*eGQNYk{=P*T0ro'
'uo48pP3zlTl=52G0|-m>1~vF}Z*N=-WF;rtAmGX?#3Z0;hlM8c+QNo&l!^O0<KJSrt2dczN_73inQ1sjl&onW`*M#C{K6Yj+T}jA'
'LNnO)S&(_xmB?)Bg);Mc^>nc$q{upaIrQt@ok}yRzKm8J0Ar1yK!@ekZ#P!&-Kw@Xc`q7Q(Wei&Qy7i!P1<XYr{OJmbkBgSx88@Q'
'?c#gFP_6^1>E>qLnc^Tx>weJ7w;8s_=Yrraz2pY9O@Uj1DakZHT`}D$9VN#1Z}Z-yz2>%>D<Tl^FH~H(>68#(GltEWg2JrVMvnMy'
'czmTn+mVjBc5y7<Fy7IOhx4AhvF#3Xl8x((Wdc6)W=EoE6W})j;T{T~Cf_$Zl8g^M+D1t9cEwV^88@ylCo7b7n;R7k1(R94u3U@F'
'#39NrI<#?oCx{u-5&%@WpLaSWmA5K;;0e+pr~b4UIr<4;X(-@KV<MEsDb4`J#K&C9l$Wo6*PQn>s*F-_BnH59>g|#l2lMse0dBg_'
'UjLg19*3CNorT_GLGMlYlnn@&fsf~HjOa{e+hMp=2^#@+Q|_9Z7tw-&J9%C)0)WpxHck|N=uw|5Z|}Zv$G_4ig#7dY6&&L6<_mYH'
'ZKqMXQUfX7o2(ZY0i8r}C6Ws&Zqx|z?!@s@-SkdRHq?yTXn>18uO_49nGm#=%^qTWH>)WBRe)|3>A&cl4wjzb$mV|N`HEj7)-Kc0'
'n0^hASl&>GvwJRSxdaott{7w&eW&zs&hT!j))NL$9G6zu2ztv&+0W*z&u86-;yhXGVa(ohucpn043oRi0~13n186iEC^@a6&nU(x'
'kJiFzIsM6&S6e2zYxMBVdy~e@(&~}C`Ci*ygu;VMTGy~u)aluGZKD#~y$4nn+$H26&$w4Fj)9yS9mf^vB*4Gb9G~?3eBK%e98M=3'
'RriZmV`tz_XP{Z+c6xoc*H42FCsD6o?|qv$c41M=MLBiKMEG}n+kQ=B2a`TQl+c$tue823-M!OnD*ZExC(2#%c=LD;dDFuz_v%Vb'
'$k*GW=q{QHNTb415O+b3zaB+5Y{N;RN6DX7Ne1T4Q5=+eXi8<?R142c{xB33)Yx3e3Tbx~^q5~_KA|W3&fGt}yNT}eK_FXbbOVr;'
'FZU<cOQDth{nq;Eu_#c2QKVNZ5}dFo4399NxEPNy-FHJWQ@&jtcY{dde}_TPXQQv>pnf=)5Mq5T4*!xd?e`(3-_L|j9E{lMc;X6M'
'80eJxy#?_#EMfy9qIviKGSXffmoDtcedy^wru!pw4E4q0&h&iab!S48=RU~lHf#$n2M>u0`E>Ro(>W<OKVDqUyPK@)X*>r!=r+i_'
'Q{vCz;J2LM2B0E5iz7D8cy?8!6Fbi*9vh&HvvL@qn>QQI0@IV7Xa%^DI`DNEY`_xdet!@*S`HFvaU!J<JA7|6>5rQt)h7Zh0l_*!'
'-Mr%E^9c16P_qyx*MTzCSd`}sF;o_en#}ZwU63Vhl7!5Q2JLmP2KEECp_nluggcO@2obC?78gIvVu;n}Qd`}V&?10cpZ6ddA_FYf'
's?VG6G8YB@hnDC|$!-*b2$-Iw{nl=t0|*iXe6*&N=jM$DihVHjgi$NEbO|<zeFxTn(-YEeM}&c7On<oF#z_T;x5sn$<bXScJfHM5'
'_U=C4qERX_cz(u)93&v<3WK4JX{PamBp}){>qL2O{SibyC0{~+&VGCufKs~ua4l-xg`)IM+6|~uzKLxRRB#DVDf`^k)Z=L>9Mt4f'
'cnO2z5N(%a<3{iI&g@AS7NK=b_a=aeVE3ReG>3TrHI;Fz8=gXG{i1d=Z6?&<nt2>T?CrqFCK6&byh#924B@6Q$485$qWe;gAvsD+'
'LEL<xFmQGsidZ9VGR$Db)K~v<JR)^jDSQ_=W}Wxy2}L+_ATfpQ0*fEgq8u7ok5IwTQh0{if=BVWf%>ptYlTZYXe2(MpfH8%=8>7<'
')en<dN&78Xx7ltD3vP<!F(-07I2`x(q<=x0?k?j1G(S!>5gOoJ1Xxq@SI|7*4!S9DnXqD!$eD)uQ6z#QK6KhVH7tB0cQD_ZG#hui'
'HOM}EJ_+hXhtmK5CWYa+AX!P~6bACo+ppJ}oS84s&?Ii2>*>IJL7$=1=bsv4;_|*J)xn6NvqRKOBpL_Sj2H~LmobB+E2RCyRM)iU'
'U>jD*sk(y6li^?aUY^ZaL_mW@oL9_2hJeUi85datF9tn$oeiO-jhj2gLIsqk)&Yn&q6Ga?t%Dk)n@0d_O}{If2Y^vx4PZt0)-=RF'
'lnFB7*nPmao)nxJ9^M8c2rC(4uymLsdQ;={xNC+K*Z^+~STyA2)jOq?M#n(5nH>5W_u2;DoHJssuaHv4qvMwsxh2NUqA_6YsPLTi'
'5YrfKn4pwupZ972Z$L4Lq2l*&sOjY<+nGmXM)bHJ!0kH)kL%dLtzoVnG736ou}E~xOS3W8=NXayHn~ReJYAfaeD4fP4t=kTT1(^J'
'TEPpr5Tn_8WF*`c^q?@{v+EJY!mfd*N<FY#ivx|uH0cNAXLm)(=kN}cAvo~&*5h664<-#1{eVpH;`(8-{-Bd?QWGFC8T+Ouil($E'
'Q3Sa^N=l~|+Cwt)d*Zo!0g?cHQNcBj-*l#jzJADIWFhX4g7*RgM^<-!UhV*kawxnd?VbbI%N~Rj!|!iSb6e+RR+Uxm)r&UHZbF7<'
'-epnj!1B=o+xn;W8tGmAZvy(s^i|3ol6JddFiKFuP4;q_hH3L67n7ceH6vi0#0i}q0ZN5*EQTD!A|OcKCr2h^VvV54W8Dt>sl^78'
'VJX~I5jUT>*9BMyoNf2*jT7~Zjl|xMo6L>JgBsL)2q88_SaH+ZZJr{_{jOXHhY8pQ9m$;A)r^D+@LjkUenmRU$m6=1W6W$9moIb5'
'WjI<;pRpz@y@rQ#?KDIKluT3gy}0OG5*<U1cJon_)?h6NKotY&V@+1mPm;cuRh*wvLkI}^0pvu636hmp1G>o2Q6_A}hj&$Fn@P=a'
'fJsF}2a#bKOkYoiPRx*FD;f>XmC9-kvD~CZz()=K9tJ7r4`5An!Gd(VH}9?ncSzvded<MisX`Up!M?@C07j(gFe{V9Ox&A<PlfWK'
'GFf+pbbh!$jB0DXr9tRZ+^3j<(~et>geV0INuTh;2M%#F9-4Y25bt~ScoQjU8656{j)(dsA{QuBWIt?N*g`4936d-#T>P^TZm2Ft'
'8NST$ZI{UefE1DR40N=_@Vn3;&!suK(coMGy^_e$YwLtrUE35josTmI*TPA=sC!FjD~fy2!JXYl%2eFgt+26ZO*>pU=)sTz#gQTb'
'-0-Y%FYexh5B;!tM2ZgXl>&hp6iw}>L(RQHt`rsie7;O`a~Fz=a(wh5qz!h@Zr5hUR#+q8?r(x#0PnyQT*J?wAIDu1R0pY`jn7Zq'
'>GCd~;`F3@G3}njv9t-79v`RED#<`y)AijwWy1h}195%+yt*6NfL33ev=B$9adsoe-LWWds)gpf8&@jFgtQ{bjdfv5^uOYOcz$fY'
'cuN{xX<ncgir(~aZ_Jlssxz`37Xoa)6wsFP3)*uAX<NSDMW@Sjc({6i(^GgdYwa{NUNjZ==gNzd;d(xIqKCA?=vtkToKIAy0q~ol'
'hmt}~_ZALEfFqi7<$ij?k!FbdQ$Aq{i}d?q&5hMQ-b^-i3+*i|wxZ_a?q+kha8#4~^^b#y>+nH;rde_#A0{bTMoQcZryx2EpU2*v'
'$vA2sCtk?#zmTe?20EhdE$PNiIAxatObW*-x5iSsLF|d=L$$4HMgkg|;x4E*3iTwzVJL~)<m85OZG6z7Pds>brx-Mw-7ZjwtBLUp'
'QCqjq3|1v0-kBfXN(A{5vukDVmI3mC@FGjVSspY~Q96w!Cmm9$W;uK>@#vr^aAar~tSiTpOS?_x366wjiCa5!4Ko)p{))B-YBL|u'
'lz7xr+9_&K&7`xTFo85=S~g6wi1INYevdR`m9!B+ay%Pt=eCVESCV-&rUp0DXQQ|$6%Lu=>FH%py~!jm3eF!?Vsqa!!&b?FR2ci6'
'b-?_;lPy}Rs9yo7*)pKD->x$P#mSfH4Y98T6au^tG~igzk<m%dwxg>v?X@uR%J*9?kn*(n0#lf+94X9fU`0Wn&Hd+%GgRr9W0LD0'
'd4rS|H@EB2W8IDr`bhowFnd)w!U@SHGkrUoe}6Nm;l8ghdC!-{BxU(3?C*pCc_;oXz&0md3XD6iyJJ3IcS0IRxIUNZEXcHT0Df12'
'_wKVSo70g}oqV}Gp8Y~ZqMyH0&MoVk9XCzpwOogUQ|buU=bxu_?zx$lNujs3;nWi1Fn_+~c_AENsAmXdHv(QlTvXkS;oD~pGs5!b'
'IRTbzXm!r{9INdZeOoy<$;qE|R=t)GuCJ@KpA&b624;5?@9+iTZaxEemv=ox!usX3ZFjf0bB?Yj{R1WM^GNN@yVEAOhDpQeEjxei'
'zSEa0>BiG0gwJ#1>dJ0Zd%05U`SRfwE!c{S2JzAE%P#I-d;N2*{3La0^z;m2`EuINl*Q*U-QWWxk_aoL>viefWrp#De>Lq4qNSD9'
'LpjTzd#==u3G<LhSJWC}ckjWR2RZhYE+<VYO=Hid5-PjN?B&(mWJZ;rid#LjTV*$ynKB3^PlED@aWQwQgGg$gz2$Z?+*G`L1uNsZ'
'*VDqLFG;U=$Iyqo7~fIcVo_H-qMTCcmJB-*Ob;!@4VHFBey?D$DZ8ue?M>jo>d;b^xprr4iQX?LIPoVoHx1(9-Z_$Layn+t@kVZ?'
'VZ`U`n}$B*bPZD+W1zv|v9p}KogN;ZT*AUDXOmJH2Ux!0*bd^!=gI1kY%jZLyJLGN^`LYBnttpT%pNe4nB#udd6c31xk!by<&4O@'
'VmDW;XJdRfHE-EXU7!FV^(L=%Z=VPp6qQREDQYb_#1*<Mf*44ij!|$|mU(}`&(`gNmeZ95#jFG95$i~=Ri+|_CK)M~J%Q39Xs57('
';)+MF_`U8Pg|dFl5Yv7H9ZYdnC4SS`WU08d%O*MQ4watX1}m2#Nei*t#X+8fglzFb`qT=5hEceEqif6Qnu2>4o}HGCB6HhRWin#%'
'D83PEIPA;hha-MSLdx!i>dhr!C?n&P(+dSxE$6XOr#@nuU%%TycQd_8<*<Fwm^bNlp}!`?#a=bk+|LXRlnIs>gj3qJYm?(4E_C~X'
'@@lS|T``PvglLK+W{P`I($bA!Jav-1hTI)oyXu*Cim~iwB~r|8P_Iu9>FJA|bmr`oR5?9N*_3f+u!@(dp7Q})Ck}Fo<;!(@<`2o^'
'KGMA$oF$w#v|jBNj<S1=NPwE4baP-J9p;=bbeNdUKE!N>MpvG>ZbLd*?CQ}bJv2?8>%|julhBJ@aEH(XogEF}v$VJ`pBCuBL&wI7'
'7oi!5$|?MApo~h0o#vdh;FKqh%x?Mt1Uk*8@p*NpMTj&ZHG^_5cT^3;&kbYe!_dX^Y8~8E^ZgBJlwmeUBXQ8<pwlR$tw1A|3FJaL'
'KMd_Jq)1zsD0*U~5D4QaNXL!K+h@=wh2jT~xt+-pW%tBnpmx%T&Z~vE`QPBWWp+UPU;#x1*ojdKExt=Z4fXD31vwti6$7{Rh>YB?'
'T`d?tn*3xcps|XJO(C}3y1DVlZgDlyv<tU7hoPE_N0Tu2wL_>C_EW0^F*q<w(g&eypne3O1j!{Ub+6{tA8KTGAaU7UATU&twgQwC'
'3k4v?okp-ajS>sh-S!KZfFw(e54IsOB$gPe`P`rU^1<5uy7aM9*Lir<^u&V<r;M1*_n3}5#MNE0G!U^@<3VQm;xpadOIo)=j}Gy3'
'+<3l5Snil0kA*dw^)8*E8<6;A#x}%Pk%Il=tj7~<el5~T`uo@fdU)t`708?LI)$`CJ2K#$1IicD?lh6i#aKOdZcSf;zc99yC{dpW'
'Xwb7K&LE{v?Yq{XE8>lik55XQ?%#2DIBgMB!dUPJPOT7=yCPnfJ6%aCgnYb4SJ3!>RXoS{C%q4`KPhv$aL<Xb++UH*5x!rghuDNm'
'6qhRVD&iH1AihUw?z`a20S99eKs;Un9t!nu!3f<u0|oE-Y0O)w{ay@Mvw|^)<~24JQ-oxuX?f1;zIS`$;Jdvcxi(FCdQU#E7@v`}'
'TIW>V$LOSa9_Fy-k?$?07lZRLA?7<`$TV)ycR$vfltN+{(W{-O&j94M4qf$N>mw$G2bsp8dbaL87+|ICPQ4Hk&sclL^As4-<NzGv'
'%CZ|1JXD~8j%n%Mgz+Ymj(46THo<avEIUDfCmP}jmpKnn0jQod3|WTGg|PM4@cT(KK)L~vfN<)HD+5Sq^jqZ6M~K12JT!o!{UeZ}'
'U*T0@(1XC(3dq2KhKKacLN{0BGtd_&VL}RdDWM89;^p4<i}SU)77g(z@8YqSo`e<hW%I#kq2w~^k(1wHtV45wBu)yQ1B`g4w}kTN'
'eMMlCv;+)%)w=q<-i5y9(1}j#Sg7ja0kHK!Us9|#?E^5tXg6%G=#X18QOp5Dc$XXO4m_dDm9SK<yu6M1+!eqeT}~3@fN}eVg8)Qk'
'JVw%9`FI!I(E^~m!&@@h&G+swCQe#m8$8{yH2tww1sE(xW7aEA@0ZL69#<@zYUw02@Lb+5nL$Gf<6InU$4=_)?ULbJHdoyXP{452'
'K>Rb`r89G(j=P(PHHW+v`qMqbG~^6ygH^VBCUHC?l$mYP_n3j5-X8^=hp^hajz<L2X)>&03bfEG!1(z=SvLxkVF8*)^DxN<_{dd|'
'AoGj6Whn+yWefRu`$nf8ksAoy+QLo(*#|O^;R0GYvO_@fKiv5xUGJ<{h+SJ-MsVv7LaBn~hbiCG+kN#b?r;)4bjKM-8{+ZyO+hx9'
'M49~HjBf|T9~zZaJ7(dDj{$2lfhoQ`*y$@qvohGQZc_OY@_(ZITM9Y2ePXQ)j&fcxY>r0yRu>L($bl=70`4CD8ovtbM29M+;bVpk'
'0*s%TW&_<RmB$ck!{EI^odLyj{3!kjxCRP46g97W()9XJJitA_x2Im=*(T8QX_Lf5LWTI|oy<v1Lpg{AXud<<-o8^F_RVm09(?i;'
'uea}1Hjhg2d^`g5kdsaZOG2koNj1cKSmQ8r{>bafX+dVj&%lL@ozy*E2Oe&cD0R*&AEe4L1QcT0z034e8lXLJugq8&ph43l(mH=R'
'QYFCZD<mKryA+`dz<K~X;5ENE7GUU!TME8QzJ8=J^e{CJe9m<D9fbMwz!FdC+F~*#j-eSMT<>oJ;@stE@WnNvtKQPvb@BKe54x(*'
'0N>lU@^)P?1rS$Isif!>>(biWb%FLwPQb7~apM{(R;U;!C|E3WT<xZ>*99;!o-_o5GSiKnX&0!)v&AZK{24C_?30;u%Pg#SGxl%r'
'$yhJi2##)i*0r=W5;U!cbi;~)n`Ji)u*76R=<JQG5O9AUjX@~--5RD4ygyBbqmvp+cdw6kMJ;gsG=tK0Jpo@F@gzm7fR>SxoSwJ|'
'iE-u+fmIvziyUr6cyP_Ga~A+;|Ds187run;0mT0%h1Ok`X4VF10vKRIKHlZfz~<8yWPC|GP~Nh^`S0Ez=&QTjmIsB!vn<9n!tn!l'
'O}oD-D?sG|u0))TbF~ro9&})kbPlh_(0YiPr!8lWR~k;FF{0%$AH=;4`FZFln8x#bUhSDVT6`F<a@aut^MiDkCt&1!uU_=aKG3hH'
'6agoA`R4GwQ7@0Md8GCxqc=RQh`JoHB`+3oc0~c-Lw9&YaKnk5*S7&Dnlo8zLX_BAK;{|jYcBEJA_F*piM~FzB21{^J?3%U0LA$F'
'VU{)Ah?@l%=<~+3s0O817zN|&0k4yKYeeoLr;#iJ;5FHF+=YapePnc638w}G`(%0q<P3F$mNTpT#7P^Qa4UY42=STbxgt8g;?7(n'
'D0>?$0kMX-)31q66V6w(5VN(?1~OZ|-XuUl%}?ec0Wc|7Kku28F9}fSMBlw8$Qb<~?b-cwR+No|X95}Ukj9LH8uAVIZ%orGJrYCa'
't*0lY&>pa7GnNC8*D>=nNPhOpcN-=F5>4~rFfre9cn}M7Ny8y$yd_<8)s+2rQ_vJe{)J&pX+}W3@$vNDK482ev}7(NN~yttPs%;s'
'$29e??=wC8tVSnctO`_mR1>-feB8yF?cHOenTWZ;#*Q3`0KoSEsU8o5fOjV3J}8W=A;^vDj^{rDg(E&3eO~c=p?D|<OP~2}%<StU'
'((wN*YsXI-On*ung#I(c<?Y4&V*|AzfNAj=431|jo8PLZh!rLj%CL)4-0RoqO}mxN{)g0M#8v>?ImnB>^Q3!^Zs@6gkb1|Bi2$}U'
'm4i%FI<t(*2DVd6F~L~Q@rgZ_(crYT0?t)7ocuL=1Dd>;a$4SIzSb1nIHWZbj`Dgvb`auu+xrYjTwp}-;h@Bzxf?|45m)=X6W%<g'
'p!X2xebnf)Z{@jHyHK~tKr=YzUhU|~XmG|q+^feXiw6`pZbI1u9;jh7SO;&;VQyE=&RzT5$KbHP5C`0KrCH{)=i=@)e5u=L*ux-$'
't9B1QxpDbY@!T*6o0<tWuy*$v<ZX;-#qg2<39%e_C*zYR2Zr?RCnG{mwmic#0z<r+cse<(l&<*#_)JJXIquKr7sij$L!;|GT<^*o'
'Bh26rrMfn+7#b7+o$%J(Dx#-eK(<dq$hehT@X(C7)zi?W9m*6uG+j`QWqs~18V(H==CYp`?=#(pLFZI5T}g;>ml(4`kvrdWHeo%0'
'I*Ivj;kklB_RC~*A3pIV*N$jRyjVsk!D;WOx+5apP;9R8?jwK?qEV4r+D%e`A10ln-vu%{LJDznBk3j$cJMSC4$SZ+`O{_GDhI&d'
'j_--GyI<uSVmH3IM;m7PzaORu-pAM&T*gjhEJzD+`jQxqa`Hyi)(TNfJ%Gk?P_=$A+?A1HIgF}hT<E0YepMH^T8O03KJ4vKmjG*<'
'hZ^H5+<MS5Nyv*@1aF&|IEK?g@+$6Loe9J}p-&{@TM)O^l)$^|;Qr?HKqp3Tc%Ii0Gj2pq?98UbiGae>4$1H^KT~nl3~{A|0XZj`'
'?f6AAaY$1%dsO#zx~I!S_edlc!M&-ZFB<6Hxo<e8r`5?qUon_a2(t>oPi$cWXeo<#hBpTE$=FxCapusmB=IspDFD<qQ-y>9Sq^OM'
'Vv{`%{bHnSVFDWo=yjKM{-Z4{Ec5cf)6Uom4{VH^tlf)Z<OT!JL(IJmcxKPWhxBykZ&*1)R%u{bu$#1YQtTN-5Dgsi8t6$q{;LtI'
'xI0jhLp9JsOf3wYmCpHG$CWf>HRF#>n8O2!0n@8X)9`3%MUHJU3Kjp9CTU$B8*`&jAMm5oZN&44vA``GE3@cA4YAo-E7NL*w%Zfp'
'J%NWQ#pap|v0I{<2u30BxG)BrX4nu&<$a<o0hIz%S}1RPGKooneq-Pw(xMZR|K{XvkBPdT6f-1(6bp9N9JA|06!h7!?vyQbUKF@6'
'rEaUI%EX?}wz0fLCQ<^mJo4twmW<8G=7tRsUv5jMQ`7WN13);!_2y@EZm6rYY2v~CkenK3&M?e;=O-mw&I;z{o`7K)47yaGJOGux'
'ur0+9ba%NN=L~j*k4Ynen<@6J1SB-GKwVE7Z~x5NeI$^8wr5k6R*wwIWh@V#DyI#gdgf0i!BRJ&)_jhb(@no7Lz!v_;Z<eqoZCZl'
'I#QVyr>%Ld5yJJIzqWb~P;TUWK$AXYhS&os3u9>k$n+!S3A`c6(T|Xt!-c6mbbIaPH)IIrLFQ(!vvbleSZ8-Q)2?!)$&l^^$@<BR'
'AT>#aAx>%IysBpbZCrcV)3>&i?*(L!h9w429%+8vRcV$tYoM<<n1xxHFwxF=Ff}rnR)Y4myTz+#3B7rRIo`bjgoIGln}}tPpGCTC'
'8qwY9KrE{#55fNhcRY2)BV=6Q^vK+@8BxrlL&+9555HrFYfkmrK2=Z6J=A#ad)|j*!R*tw>rnTgp@yrB>e=uck1%{Ib#n}nVDa$S'
'BlZL->Shn9q~}O?x9Egeh`d8PQX=Nf3$}+O7((Hgds3x=VDQ|)C|^QA-sCx&D0`+k%T7&e?1<I~6iUB3<%4Qkii@GHRs1pF3Q4g*'
'9<al(1xWk$bf&r|9??TB+c2pg?~MkX^1#YLgw~#T4JoR^P!yO`c47h{#6da^sG5xdMmU`JkgGEQ0i^SCo+UDvRUqG|?+UCZP6Ljd'
'W^dl}Xc0CuB|4SNgrpFA_&LGafZOk=EVDE-I1pwictwuXer5yy3TN;+u^9)Q>FZ1yTf3td=>TWT_!4@RRz1>B;<nk(rgHI$EC&qe'
'Yq#Z_OTg>_y0X&^IL||HIEVykcYV^)C7`!-kV%~`S8ld+?dqWEpeTx;uLQt;p^HcNH2AY_l$MxzUiM6qb#A>p@r;5KD7W*{Fh7Gb'
'ag`6JbR2Oqh>_$3NXVloAb#c<FyU)E2nanHXEF~kKP~R-&kY2J&c4khjJSR9r9GOXr53lP-v~Za>M%9OwY-NE#h`{=Qrvic_(3a)'
'=Z%g+x|j(=wwnaw`F19UW{w-vWOjs$5R9TH5NUsdn>b>R0!${>)B>Gj4m-3d9jEh@Ph8xc8l}jL&s9P^%)EmiMl$he(&EX)3R&wk'
'pHDqf6O`biEx1U}VggO2qGv7`O43KX825%J12yYWrKUw@P&uqos~*L_X_4XgVg6F6bLfwu#NZ_`XlI2u{soqGx-Q1KZA&|+*vv)M'
'_9iS&<bjO^z13SR1w&Iwvr^WsCj*Cgu|G*07aDiRS^NP{dj%Q|CiS=~5cI-xW`Dl!lqXU*eq+Tc%*7K!+Y3y%Q)DSUuC2@?Hc~dD'
'36HcfY>O^aR%68-*llF=V9qR?r?h$^8bu)*(i!!2-r93#Vu9jo$h7J=U=)FqsGN7>{5t_phB;2OseLEZOaurUec>K8vW38UvMEfC'
'bh-TpzP1CQ!`)2I@OzI)i<~n9@onFR29K)6#lvIAwP<YSeuQ*O*XHR@a~|tllSyK5ndyywjugZeRq*b9v3$-Kh%Kq4;Y3k7Y6-X&'
'45r|=MyLp*wTNRg2&#5m6yR5cfN*6%`aHuG-r01ydi0K`qcQ<ny?EWOe##O}7kg)lJ9t_=O!R|qdi-vJW_j{(FZWGN>PAPBtKbcx'
'1l~(-I$W74HVr%Ed^NM-8sRf(5PW)wJ&y{mo#%QDG(?eTXU_YK;|4`;Be<f1(KlZj(&kDXs>GzlN7`S#946m2T8=ko%efLXWhXlf'
'c$UV}BbK`hT(^SS*)6$9nUOVN$(G`{Z^n6Lx|jk6$cfI{7<eqR{s5HC$2ipCLE%mrP!&DDHlX9|bgt5+9Q)A(U>qM3=1;^r;3&bp'
'0xg_JK~>WmGJKm+ed`=|lgu&+64uR8_nd&b`^8@00{W`#G?i3vIbQ;R*P!p3KGgcu2(3KCnarLWV2;pDAcWhP&l5~Erg3x_xJe}E'
'I*yd!CwUYXN+xbg8SQcEc$Cn4P}E*$s2=wZf?Aqyv9l!ZPAJ#k#CO(@RCt3*ftYQ*%7}O$Myl1~8u6CW7s*mn2hV5EdgdOfG$tZH'
'CxJwS_Zo2yVvb>s63T{U9;u@PZLREKw8xnngd)&VV3p$2j%fh7dz+b*T94FY%O0lL!d8FoyEXu;&~U;~<PZ-=<#7<;vp(x;%AW$I'
'A!a)t-RQc*%LBXY@J8A`C?FJ%+DIq-Gt15}QzQWB^KGaX5cZJmuh6U?>3rj+Or~5HvXF`-Mi>LL+AMmgX7k{ia|_ffB!vS;($peg'
'c4eXQiL@Fs$2~wXn%fsf_Y}8SOd@_5sl!<9z3?WlQ9NW?m3j<04TF__o`L2*CfKYqlr=hi(j|UNdXzEdG+m5&4hiF%NyWlX!_eyU'
'kr}E-+_cDn!qRZ07+ah==%dGRbDe*G{WZJm3=(LNgPds3yd&S7YO>}KR{)ZVfSGK!8M`<D`Di7Q-FS60+Y>025GUu|80wvj9693r'
'#t)Gb`~l2`5(iv*=V7VU$;dK=S-SB&E8Tm^{NfPE_K*T=Z@dvy%E$1)2122xfl~*ud89Nxb(*A;Gl)kF+&~Na07S^gN|A1->j|J+'
'uIZdWXWK!G8hhN&VWZKK8f|uVwVr37sj`|W&Rnxw2BYU)@BO`&hqKZv#MEzwW*o6WATUW`#*d9!9*nDahmlCn;b5-rt4#DOkPx2v'
'd~+Hrzl3ukG||UOJA61>oJoZ=pe1ur9}c#<=MpwX54lkE#4UhmO?t)X{68r%cp7MAlsy~t1|1=}9^4xf_#cl_>N7|u50`!Q2*Tu%'
'rX*iagHH8uLGUVyo}gHaHRF@fazImBjnvj^ua<9_xQr|Xh5vI(Jspr*4;6oy^-74Bk!BOt8K$M4JQ&^o|D>3zduSl`DY<*-ycx)7'
'T(1n00LHO<vBN>iIdl<Rsh^lH=c$?_#M;xSEEnJNj3ixhe*%mbP%EFD5qaAV(VW(X4yhXA%_0wWr(jt_OfLb1zK}_@ar1u^d#GPm'
'g7nX{An`R*2W-vjjJwGHdPzaLZL>oiM{F|VtGI0wXgAENlqb`@d_c>PA>SzBG48p4u-h}?F`f31dglHy4jgtAk~JrZ#fZN_>YSDo'
'MK$rG%?;5yJ!qW##L7xz;*q0oQ@EI(=9fJKoh*78_sLy9e0fc6RFdyNddnf}t-HgMfqd}DC`yShJe>w24A94%Pi!dKS~9(y9g>YB'
'gu)NK@OX4_2x&`qx}I4yGcvPySQ!LHhpg@#cy!h0eQy?*_E0kR#M+0>qwXPoipc4agT8N_C*G6!JOP;jXZOy4<@McZhl7BqhM1es'
'fCX9oJP(~n?DNiKl;dP1Aer>$P;a7i70G0p++Z(S)}B|)@B%674!M2YSDOHw7=?8zAdz`~J{*9N;*<`I7wNmF6+a)E{2AhI>>^{M'
'N~BHG9`d;S9`jIP);*!`yUVuwM<I6v2T24qLcZSpU^d|r+6E1FeKC)mL;0Zg*8v4O;SDef7F@XzGk%llaBfd0kG-B88E;4n3~2E%'
'(vzBVkLHWMa)TzbNw=Fgj*8!7-|m9M#ZvKuS=Md=swd_Lz4!t1Cj26~w-#4BZ%EZEo1^JSJpfQaBE{cw`ZFzm=R$(Aq(vI?srDQ!'
'Mco72u%8~#)N+fbrjSuxLZ*>4c1XrR(=f5z#dACrk52>o2kvnmGM>77Bfm$zX-{+y|L43*@z{v(LKNPBM{Y1uHJ?nL2V5<>6Ld15'
'z`J5<xr}6cpcEXTlbK}2p@nsV#+(vj&yCa>qD2tLGvvG?opG{l@;>7g8||%~LAbno>|n-F=}H=YWr0&DpyC1+BNbo;DK&25iIlK{'
'Ly|N?gE)V~xV8*U(vy2UIo-}LuI8S^)QC1IN{-cH0m#c@9J)ymYCIx2m_bLi(cMuYsiyACX8$4dKXDl2g+PK2*pmvRc~|Z>p$54l'
'DZ1Da)%8vaNX>lRA$75ilCD&4xfh#$7#xSObNPz%tI{At^P(K8XQ+38Q&jmwosn?(?)Z6Z4&#}~C8wB=WBE=eLZL#*KBRq@Hp$QN'
'-tlY@dl&ka7B%F!dUu>l;@siAiQ&ImA5Xtru^pI%(`fED(fmkP?CA_BGX`MZcbxsRiqh_#znHWrT{*+RG}z{mHL-<FGjo!h?)qY2'
'-$R2A5$g!K>;F2*gEqHyA_kA7*;M<?Q;j#End{{!YY{h9(!((0Cp2CwMpiI@?O`@}4Kcf%SvjDr^E$;^5|&gNCZ5omJq|_Nc`Ug)'
'kb$fxbPYpe82`u2Hk!?Hi0xpqFUd=f5qghyt_iM$5|3^lRnpzg1*8yPf98Ap@m@R);)YUT!2?i2zD(!~*?(pC#u_w(<(9j9YPd}d'
'gZWf*_tH&L40Q)?YPeo>ei`>NsvFuv<<R-{axU8TyyyZ1G#*b!d_i`hnK-7G`1X{oT8C-!sUDvfa_k-bxsXoX9YmA0Sv5fY&Cey5'
'wUR@TIO71dLO;9f3%yE5HXVo|-o06c_OTUJBR74~+Ovl7^(EiCm_8Jkx*>D*{wm3C(3aKgS|OD|9p-FfBJTakX@0V2+9e&K0T};+'
'x?K#d>7Ngd3eY))&xg++>Pa^C1IV;oAedfeit9Zbm2O{Ziq~skMoV#&CG{6!yGOB5;I73jYwP~#9PhpyN*m~h+`i{VhVI}hrW7Ag'
'5yVzzY@NwEwZU|V?oTd{)x&+nWx6|mF^S5IIEv)rsp-ff($~v)9QsKLx+4pk@J{&+6?U($4s_vKV}jtlyjiW#L6FXX=(^{tOoBF3'
'6yIy-Cf5L^0mwFooCFl~mxs<Kt_L^^83H-G(n9GnGzFwkF)Hi&L9}Us*eHxKtWgy4%oIR+^hJ1xLx`L05Uk{oMBJYo-kq{}#c+TY'
'^7-lllGl9wl<w!MhMf>Z1`wbFy?}fPm<ZXyE2kU;qK(ZGhzio96W4~WaR!iw7}8VtjBzT)DF?gBs{$y2Ww@?#Z$0U8Vh7R$d>4w*'
'sYV4uY1v|%kb9l<{}S1kz)&!G1z-e3rg*CNVpHh?Y~myICw{V!e<sm8h-;#3;MOmFbv82D$9ylJF9|a@awS+jXb_U3x%Z~_;2sgr'
'J-csdSU{yNWP1JhMHdD;b+U(`Aij<V-Y0h>!?qC!lx~9kmv7l1uY$lxp2L@g1slL1$!Uh=dkf<qC!OG*c`J8R6}}e?F(Z=1?x><-'
'NV`_+pHgjN=8;1W-g10jQ&Sj*)rZNsLQcmQJuI+(Z(^gm`=-{SUjHz7V8n{RHUYFX>okE2KjL9nQi1<4;RDAO#BHLARt>GX`oR=V'
'^fq-5&y6Kfa9>D2Fq56b9pY|6R2>KW*l;iCy`siJhZHD=cpu1;K}~@eyjF^tDj66Ky#VE|Hhl>I<zbWUJ(3JGWM$ZEmZ#O^6t~`B'
'Ap3Q+cE-Iu*Ls<_k7k?jI^25of--XB)eFqX6I2?-48B9UR@W0$9uk(&OFd7HN2D7<%gnSTKo7AdE4^L8Wr#2()y^Nq17ZV6<|YOd'
'UDH7K7BCI@7o@!6EnyEeMKJ?x!Xxy+mF~`NHsJNR=;?xEf_8|qqGaqIEylaezRy_+F>d={!|Ex<MT9X`VliWq(R8sSG-Fja_dj5c'
'Q%FsUL&BkgtUm}G$<LU+T0IFqo)1<JW-8$)tgE8wx*G7mQ3R;*-Q7o(Oz%%IGwv+S=xP!MP+mi9Dz{P5wuFP`VX;RJap6lA!QE9f'
'H4YcpuOeW2$*_i^Lb)P_py|qn`C;nKb<CMw!W?Vbx?uxYA?Cq>Nm3)3Yu(ESZ_gZd#*y|<`Fts|xuNUD0cCy(`i$}*{n+s~U@?3&'
'82{cPfigUpYN5B`dWzJ=AZN*@#BS-WdWfMT7}V&g_21Be=C2p~N$VFdzzK%6e%_e?Y{Eb2IXNL+j+7`+(Z3QdHl1I5dYvTrQ6u3('
'=NCZ?B?O|CD+W4K80<htV4RxK%t@iI&nbMyT`2}vPjhxD9=i(#mm)n|l$$;uu(<}#@V;eI=n%_MWv#){LrWLpX)ZKEXb6+<O_tMg'
'gyC)V=fWeOJp%bLA<MXLX%u;J)9|1LFP^(o8%fojgQMR=$t*@~V)s**8yPW-<=wuNi~Vk2;$t_@1E-TEhjkenF9R*e0}1p!^5c1_'
'e|e(I9#8_HV&2_@ZE4AMEn`hW?7aSC<IF#VnEsz<c;Z?P$IfkRDE|(*F5E0f?ohn|2n24D?*^J4#7iMx$~cFg;5slaAd{|WVhu4~'
'y;PX_{Luv=XHW!n3D!GgfMGg)MFb;PJ4m53tgE0W%D4#$&z52S)9~op6q?>MWPtQ&x0!u3z_HZnmwV(EGdBa?`WUyW{U+1MmkxL;'
'5H(=R1BKT<Z$r+B@+jnvsl<_(CVpY2Mkj529ec*Hc)(OKZ9uu=zN^J_<p5K?U|mwz4kU<;O6YJ#sgNj}(;fKXZ&7rHbd-P;K-hC{'
')2Mw__Bkbvdzb0i64H*IFd82ZN?8VZkU}@tRESB-(7!=S`6_q!dQnZWla}&@4>wwsJdu+|wJ_fvu0eA_CIrh@6VdHOs-~JAF6x8s'
'_HrvRykFXs>t5dMiZe`yUXt+6JugFU8;<-+_ee7sgZ?FAn6d)G;65;aAC7zO>*AIl4+Nld!!xl$%&G(2rkecByX<ZmVeB0(#Q{5U'
'`;~U$1MH#alCBuSeyXTYLWVJ%K1Z+5O)6||-vF;TJ_Y2_<YadV@ADUTOAB4BYklsP>9Ip_<g$fJ<gWH836xGI`dpt-Y<uDl1*E|w'
'&Kh8B-~^A!_T61|#6X^DwbGXBCYB3%VjNWm-T2%rHw{;r65*m7TnA}{99)v#k-1g?d+*&TwPpAlI_&GQr)kAv2()g*9%v!mIBBqq'
'^s2<o?P@3j8)hH9RX+%XWr*z6DQ1m;fzB<u*faB6t}98o+%r0=r=Y~5kf(#~lZ0pbEU3`8<w`Y`_}cn?!1WJtybUGKVYp<f=@v*m'
'CIMVDqux_|H)`}0*N9Lc;lB5FmFi_lpq`}%71E+s(!KTk=w?vr&R@hwGvtF&9}E!accI9-(Ur?&5c2MEbGL0Zx(*fm^{{3hhtS=T'
'4hC@DC+vogF%=PY7w3&uEQ5gHF1Y7sQSKV%p|4bD;@<ET4NeY8+#5l8lmW38b3?9SS?;qoqwVHQi`TRvLK`sAG~dleEV9hGO>};<'
'IxsLdDolecQ&_0wX^t8C_;Dd1yKT#-%v_eyFR%v|FyMdyDhJ-*?OcwViz%P4l)a`iMOl1C{(>eiJr-lWn0XKx$7R4by@Vi^`g6rF'
'=74AiPJGYbT3<5b2QkhJgUY-TNPBNJpKdomE)3ZqC^&9$2AEJ-oXoJTdQ9h@N^rJcUF}NK$F9X`Rp-%bd4md)^HNL_42=3?gZD@w'
'0Ril3#`Q9I<kM}d<`WN+y>|3gnT%<LxPM)|7SiSAaPyB8@aa7ORWQjJW0bSk4x+j5leC#dMpm<X(%G|Lq<uK;G0g6k(gt}+*vyU$'
'?cdxL`9|Xwoc>g{$uXua#6^T-kgdPfZ=;zD3_GqMsJn9|<Gg55n^=c*E~To%nd0NLy@?xrR^NaO;NCvW1x7!~)^g4LRLQL?r0&O#'
'L7Mxis9=%^r|_1Jw7EZ>Hvj{fkJLp0up4OysmR8MdnFhNx}GD0NQzbh*dezs+;-;`81V=AM+mbg0Vq<>lPvnVsZ7amrD%DuTwF`)'
'g|db$#vuT8y$h>RJpXH*$2T4DlZ^{#=dXwFi{DO9**roxaZxuiA8qH$Vf@Er<E|sOh<+oS5YLYzC%b=$t{_mj9)fv9Wkr4J6xG`4'
'@}b=`CnI6U5rem7?X=Eo&nZF5d@&%Evj2xA${szw-e6bkKEUS2pT>MQdpSM+9CC2RkK$cy28!mU9cahV=NqfncJm21jts+{Ze6x`'
'83p{<NRk*o(q<?Vp>E3?f!o|<qN9bQL6}hDeU09vpi`=c0BkW`CcM=oklQ8F=5`XwwECZv1)d`W8%u_Z{?_OIJqJs>3eXh8YT{xj'
'*E~)Tg70~R9Dg!HFwX6#EonPlT5E7>{rq|II1K%tu=$-2>pl?uIwMeEvO5ppja~NFJtEq;T^Pl?sGH)rxq%}S3@&Kb^G+YO-NAtu'
'3ya6tTs+Mk9LodP^m*tT+tTLT9BU1lAl87iWbt<aJ2TJzbnX0MfDL`dd0Xb@PK)9kCMf=Adoj(e7PMZ|astytNXrNGvBiBHIaZfe'
'i-o0t5q<ZJG`CtT4-bJ;={XzPrTRo_&s6q3-ee53E&@$`47WVu>7kU3;!D{>tK06tsCY}H{`Qpe<`xX&EI9&o=Z>0NFqWHzsNkie'
'W@*8IF9LW+Zg-z4M6FCEETHi>6%bzaa;~`1P`B36G?3o1dlzFR*3o`c++i02hiYz@Bh?|&7Nbyn$`tUYd%zojdjKEf2<dvEJ!*Li'
'9AW>iYG@^R5p^bSI#AbZ9s@-_i1r4G61AQm0jv9DCm2UPD#2|8#Rb4(nCd)YGTa37^lhKNr-P0hhkl;j)Q>GR(G!p;GJWw>_#uSU'
'I6XRP`PfKGWmFdEM?A*InEc1A9&nc*yZLPP8WOvW^6-()7e!~bRT9sx`=q14nkS|L$bE49$`O*6qdrS7WZh5dDmSC*n7LYZ!5L{c'
'FKaV-SvhvXC2pN+tq5ET>8v63=DE2Ibem_MclAJrhVoYEx51J~+s9z^h$n15CGM~cx2g1?&2vDh5_7Tu`q6oEUZR`Ro6ZsT(5~en'
'ZXoWV%Q)~~WHjB<<VB+W_yll#dNSK$wEYIyAcbd8eil7E=gd=Nls?2+mY$6>Pl<7vd$|(Oo@ebaYCzst+^2uch0Bf{cw@VFS{!Nn'
't|?)F>~h8!Y|RkHexyd;GM^P(aX*`g3L>1?G(impTdpHEMi%ZElZchQKYGqDJ^(dAP=qq~ZMl2wi2ZQHN0o%ojH|n;{vl#z`qtUv'
'E)_238_M0Jn0BP|#Sbz?B(WS_PkZWAI}I9mfSw3<_B};H0E5&^TAUC{gxwQ|%QFse1F1RR*__Plt|>0wNQXijuN=~2$+~&xX<hW}'
'!TW_g`fAdQugy4DTs&E2<`=L>&hHK5JEXS2xt^t&&_uW`is=n!VQBP$<!QRt^5}o+Ls(2sepxfcwFBx;5BsF&cMBH-dGvwEpP!pT'
'cjtV~<d$bIlEJ46PBnLw4I@B0w|&i^Q+HJs=>oTD#nVGidI0&icN)fh;&?&Xb8hKTx8$mzUU@<YNWe2mz+R0bZ8RPYGmOj~)FVtr'
'pE1IO`5@=<8E3m}Qb~%R4NIzgb|5$Alw0{o2R(ktmE#T6LWs`+5&_6xJ*vQ|Z_wN>oP^6jCL5hQT-}aUB}E25DIF(i(*hy&5G&9_'
'r2dZELz-<EnGUt>(MIIh*q9Hg;J%Kf*-T5g;@}-?Jg!I5dVa6{j&bj?-gq1yNXwizf-2ybM+y#z+znv8+Tz+`)VzE0_0-3MhknWV'
'BLMjTy^eH~SVE6p$l;!+py!i08_X^~z-**DFN%dJXDC+NT_+5e1K2hDIW=cg7EC2>GC2!RCkf#$>Rk`M(|m2u(5j3R<$FHI!=XO}'
'JP%C7K<|$fngevrlGb14s2aLE<SUZO=|Sq*KK3v~C>9{@p6B>`z9IGkO0W|$k}Hs^hUI(p8rQvASkeTPg(0HrPeg$*#4MLD;Pq)C'
'G;9iHT0op7q~pWIAUi3?3Ew>pjqxyK(bn$QY<un$4i0<)HTH-*5@>s2O8q#~oZFcL1qBMeKVkO~Q#>=lA{Fx!xjoIJ2He!+CXsk('
'DoF4%P%D$T$MxMYrMI^BMUBgQ`EI@>Td%V5yvo=MfDiTBi=jwYZsjNsiy7x9D1GRSH0pbh)P7>!NXg=B057H|=3c%G2d<S+wuL8S'
'L_T(lLJ~>E8e$?5saGcVwauE|Hp;$&C>?ZpmiW<>Hm2->!-X7G<N`3!?B6GEbV!I7{n}t&pmK|J0IhA`RwUV85)Hzqlp^*{WNBa0'
'37-3dx`#p}92$n^*s_?}C%#g0TLx7V-zCQ_z!A>P?0IORoV!T)mIKc6o;DkJ+d%ycY!lqK4&)Vkgzu!e#=y1^I~A5-HKuqR_m;*|'
'2&+(>GF^(3lHA(yZHJPF06^@NM{bd^0KZ@0-EOjdy+0w|%u;lr4mda?5#xdYfQD9}$4&9-t_ZZv`p7ivn~-6wL#CSqV#*ZHGUxYD'
'gQl|&_$+DiFZDBf<oF-$XskqwA6(A9;1j2v^tN!mreEkpU|KAhU}gp%P3;*{@b&dwWPTz8^e{sZ-Upyg?Wit^NjK5S3oS{xIiSZw'
'xM<VFD-6w%-6gdfocbAM-F832fS9m6W`^z|9&}4WLk#+@-K(V<X_#ocp)bS~Bxqv#via$9sJIEq<Z?Bhj+D^%99<&&)06qk$Vtb}'
'%OnFx%fMbqAuPnr6QtoGkSdw+%!*d3iyTZjh|f*7=jE$pa`#SugCq*$?q&-Uo`AikG#+9IcABTN<}vSE%kQADwmccI+@+)B{>`LB'
'zs5#=)wyoIZkVnHvP^QJaSPhafoN3d9Cw$R#du}T^CP@z!{JtOS`#6IjYT3WLF>nQhWq|PJlv{AHpOiiCrMb$%7G7FDF2;X(^$bU'
'Sc=HmbL~P7!~~*Nk3AldK!sC-5hKMhN#tqVaKS83;yt*{<45VYSSH;r9;gsvBa!e2`%|w<F3m<}LTDjv-&;HjUk4~0(8nIxX}T3Y'
'Dt^pt1QsQ(9_}<5ySaIm5m{0?C?@oeFz(^qA2~fT(DCx^VNE+?kXSA4War9pnrc1Fr+kS+4c_+To4TQc?W+8Wc?Px$q@dh8c(Nv#'
'1MqYBnIT^WGsFL(jUOL^K{=44!g&HSUfiW`&UpMwvrLDWUU1;&({tTJ3XF)dRHcM5@2&A-z_6Rzpoe%EvpfiqJxim9++B@iKq|~B'
'@sq&#XfI+E%2`u-9~#>Uj9`!Kk%#a!LrG9a<%BHmeb8<P;NI~W;;B*ZpzXnqmy?R~ydC(EJ@okW5L=APJw5-Vq!envb8d*5czQO{'
'm6N+O@`9Rl7$An%=#-JGq^lryT66PgGq|?*T^et@=K-1rIknUiLu)sqc3}#4M{~Pk)7v#ujh9HiH|DY}Fk20E9{Qod#kt7bvw+VD'
'kb!&wY@DRL>FJNFA;VvA8B$4(n$Dhb@@jm+$`%jJhLJMI)?uP>G1(I3nSPb7e&%DCtFD65jSaYG4RbLphT)nK)E2<A?wNXK6dts$'
'#l3{pY`@{WK$1?s2jFwqG2$-6bDW*L>m`Z;8@^LaH8U8)bZZ@+TMU8ia@5yDJPftlV>Lz`C;$T_0jk3UBD5o?v`Nv9Xs13A`|lCs'
'1WdIS{P&Z3%O3hlq(X{6TwHwakIhXAI;frlk!j;4{sgj3BB%YwfBb*{KOG<i*8'
)

T8 = [lambda x, y: (x, y), lambda x, y: (-x, y), lambda x, y: (x, -y), lambda x, y: (-x, -y),
      lambda x, y: (y, x), lambda x, y: (-y, x), lambda x, y: (y, -x), lambda x, y: (-y, -x)]


def canon(pts):
    """Representative of the class of a finite set of sites under translations and D4."""
    best = None
    for t in T8:
        q = [t(x, y) for x, y in pts]
        mx = min(a for a, _ in q); my = min(b for _, b in q)
        c = tuple(sorted((a - mx, b - my) for a, b in q))
        if best is None or c < best:
            best = c
    return best


def main():
    cert = json.loads(zlib.decompress(base64.b85decode(''.join(CERT))))
    p, q = cert['p'], cert['q']
    assert p > 0 and q > 0
    s = {}
    def add(pts, c):
        k = canon(pts)
        s[k] = s.get(k, 0) + c
    # (E) rows: q * E_A has integer coefficients  -q|A| and p*(...)
    for A, y in cert['E']:
        A = [tuple(a) for a in A]
        assert len(A) == len(set(A)) > 0
        S = set(A)
        add(A, -q * len(A) * y)
        for a in A:
            rest = [b for b in A if b != a]
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                b = (a[0] + dx, a[1] + dy)
                if b in S:   # (A\{a}) u {b} = A\{a},  A u {b} = A
                    add(rest, p * y); add(A, -p * y)
                else:
                    add(rest + [b], p * y); add(A + [b], -p * y)
    # (P) rows: z >= 0, window W, pattern mask U (nonempty)
    wins = [[tuple(v) for v in W] for W in cert['windows']]
    cache = {}
    for wi, U, z in cert['P']:
        assert z > 0 and U > 0
        W = wins[wi]; n = len(W)
        assert len(set(W)) == n and U < (1 << n)
        full = (1 << n) - 1; comp = full ^ U
        sub = comp
        while True:
            B = U | sub
            key = (wi, B)
            k = cache.get(key)
            if k is None:
                k = cache[key] = canon([W[i] for i in range(n) if B >> i & 1])
            sign = -1 if bin(sub).count('1') & 1 else 1
            s[k] = s.get(k, 0) - q * z * sign
            if sub == 0:
                break
            sub = (sub - 1) & comp
    origin = ((0, 0),)
    s0 = s.get(origin, 0)
    neg = sum(-v for k, v in s.items() if k != origin and v < 0)
    assert s0 - neg > 0, 'certificate does not close'
    lam = Fraction(p, q)
    print(f'certificate OK: lambda_c(Z^2) >= {lam} = {float(lam):.6f}; margin {float(Fraction(s0 - neg, s0)):.3e}; '
          f'{len(cert["E"])} invariance rows, {len(cert["P"])} positivity rows')
    print(json.dumps({"interval": [str(lam), "2"]}))


main()
