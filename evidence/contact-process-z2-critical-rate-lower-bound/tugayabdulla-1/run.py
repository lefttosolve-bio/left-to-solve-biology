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
'c-ozvxsD}ElAhnC<Z}Vvm)5CKAVzJpMuiF&P?!M-zB~WV+{`npPGn_Wj!@IrGERhtyY2Ry#sB&7pMU)0$G?^T7_Wb;|IvQDe*DiL'
'|7h#=<A445M=t&K<KO?=fB&!l<KO@HkAM90pZ`p+^skrx&Gv7xf2;l5?BA|`vt5(znrzo(yC&N;S=Z?QeR-#^eqD@Sj9!dhMAxl;'
'{3lzP-SA(pzj973<(Bs7ZI!`-K0oYVuQ}67MgNvPTU|f>z3A_?&ehBArT5kI{^j>^)n6s=-e=CW)!t_Q>9WdWQrkKA)JLkdJlutg'
'{+emj-EuE&?42K<71!pOdo5$;vC9}gUD{Z7&a-!|Chzq0xMqu<JMFf|Ea{h9l#h$Ffw_;IcTKH)xg;)~ZLeH%%6<07H~d&!nQfM-'
'OVe*&GA=J`>vdKe^YbFJ9ba2*m!5StrR3J$?v@W5^t{q6W6!;+uKwvZoL|?;X*qM%S<AzQm2(>%uAZjdm}9lH9-d~*(3`fbi=W0A'
'VyiD+@hq*(qMOdT^O)M<pH{{>YcK08T3%T?>$h7~f4@;j8)EgIa@}u7d2aQW{?t>dEUZ4VSN&L)?v#4TYc(C~!;9JtTaw_^(#0En'
'jW2J=wPg?STADiYmFt&VVz=!}f-uMEJ?-*a2Jz#abLBPr7@Xe2+h^l;iN8*7&(i1bmcYd@RBpQCE?RQ=MV#*~yKX7&+$-t$zJ7nM'
'ExNGwG`jT7Y+qgq|KzQEHffZ(#g*T@|5-=wJ889IwufWLpX6nvlvma17d@bSd1)~gklGvCiM6z`{o&dVmd{#2(V>YC^*`5dIR36V'
'OS6uuovV4|mcLwzD?4#_X;R@kf4vf8o;~${WA!mx9>3x7kA+CL?IG!^qohZXzW0^|Niu>dwYq<Eg!lTAR_moU-M{ZIH|668I+WD9'
'G~=%N_gl`tuON;pYc!d$@$k+cwo<BBEF~5grAcnTJ10|SttFEjsn7B7i*xgOZeC>j;Fgtsk(u)ADdkd2k?tNX>rB5nCgZS@wI{WR'
'y=t4k5w*LQ65dt1G*j98H^P3eAEoHxEjv)>{-eFO{Sjws^Chif(l0c{y;jSS3aqu2(!Y5HduN^1lC&-v`JTR21otsZ0;QuEyOu{w'
'Tpk=NcDOAWhbEPt_IIpdK8-}JY=l1TKYPqM`l%x<V!xsN{+<OtekV;N^|iCMW0Y@B^z-l9nsUyXJhU?F9}3k~g3|x81697%cyNE}'
'C+=^3)z$P)t+w_JM;~twg(I^quVSV@S{FatL+*!Eb1t)gtKQ;AO#&}ZLef_2x5D=6q!0$F6nPcxZ*1K0TSnF*bCKbne{0k4<E1zC'
'Xh~&RKWWc$*tO+i)<)_;r}L(6++|w`P)%EAZ>IgAzK&q7fsU5l(2DC<p7*(>gt9G3N|BA;rF>yA&W%@<b07uObnR-t<@IneSHZQ!'
'0<_V8@ptcf#Q<v-xxR8_%KSpro;zx-sHZffokse?cKVj;pv56NZQc7D5%cA0$5u_!1ia+$e1yC7j^|%@T6OeQ{y=S<Cn=DTlOtca'
'u3t@Kxz_Eky%eo!uNCv@;D2%R?^Sw5Su{EO@<mJ9U!I_yw&Y*RSDUx=lKV^JYEi_Nn8~Ec5gK!U;nAE+N3SeGPMF-s^bKPiJ1pZj'
';NdN&seQ?z=HyA)$$OJ>QB3sp>zSh~ttC^Ta7A)fzvIw+cuzK72bhxLsrs-X9}K17AZwE)eDWmwZ=~wpTp@>C&Ix<W2j4gUbeKmJ'
'<WR3E&8D|)<qyn>i-iKAJ_v6l@8wGgIzBU7E>)u|$9@yZ&)d1Bth%g#ltX=tMt^0mzZ8p=GWCnTo@{)6W3s=*GYYn5#*<t5H{Slo'
'FT|L#fE_is_8*Cyr9R~4@`EbBAnk9oft{W_?o0}!_FC%t=Jk&#CWQ-4c3nY_Z08@XjUOs9#L1U2EOV4Ex9#&L%+$q;dXP4IeyiK!'
'K~4TmU+8>ASo^oT{h2L?JjtbV(vN0ef9Qi<rjWs^WL)IIerShx{x<<8tsyPe(cR@6fw3*G#L2T}1q-c=-zdLNzmQcb3aE5gss53O'
'S;(uk$w_H4ll8{iUu{~%gkm`IIjF@y+H8A}6rv<EHF;ihek*nNXH$}`NJV_KTK*enbk@4$-^e1!)YOMf`T21tQjlR%kX#k4wcNi|'
'wO0%!?22Wlbib6vw<mm!c_Ou>AVB*+*B|P|PbVQmE3Kgbc6=+zpPaHO9i#9`Ay@jwtUZWmMQ?7YS{QTw;ql*J>xqi43QDW)za?>3'
'mgFG8u`?+;-j5#ThsUU}ph;!7n#%mfvf0j5V*91*M=IYsf>(`9ITCXA26^G%xOw*}@>F`4=8)I@M=H)3Y!7i(&K>prhYs0?`Q74v'
'MOPApmA<v`A3QA{(Rpc8X8jwydE}^~%XQ9*rhlVb^W&5M>U&ENIk;Nq-)55&C@bQX&@0~GEB!6Wid)E8mKAD59X<Vj@ahK}W_Dpz'
'1=O8f`H%lX`9rsviuvT3*Qsq*?6=QtbsxET^1K!0jFV3nwUg^Z#pk^0DUygfU*aRVR#k?1__DUt%E^Jtzt*XrATGafre!4Le7EzY'
'T3@9S^l<%5o)77YM&w2*Y-wFV&Ut*Dy06r?`~bPx*?+&a*wl4LalQ=jp*G!B!Au)d|E^<HMC~s<Mh38uRdSkEuh<$-Odi5?YVYsw'
'H0sCd+dfNLx`EvNnWYD2){7o$lYGhRBH=Oo!ljpz6VjUG0E24OUEVI-O;$?Atx_dQClVD^rzB^(kCJ%SS<qfjN4NLW-f6!cHczVm'
'=|puDPn#;r<2}X`uW0R0M<7X1^hlXPPDmTgFV5+SUvkdR<npxZx~G(9q3l8`!jvskwodK{f$~Y8KwM&cDNL<*<sG-(pNQ@3vBIOL'
'gUb?-H&&wRSqQ$WMT|il)TMfvGLn_x)XDSXS{>>kw#*;oFi7XE<a+~$Dq?AHN%1`we`=>C$ufc4f7}O!wG5Ng-0qe0HAfad!4swW'
'R`snIG?RGg_{N7gB%XCrc;IOzwsjQZ{j8&u%<9x<ak{p9$eENSA;HqOKXJ5|!X-J-3Ocl5J8sio(|k~isAurQ(5egRCPEG^G}fYJ'
'OKE2k*4yi;kk@N=>PWg)hdO;T$9_$%PmCtlXXN15Y24YxW?JMRCGT|D>iAcBfp#Jg=;fu*ZR>4hdiBS+T!P;yiBa_{Yx>G(lbV>s'
'Fgjeh%5jtak~Ej4Wr{&p_0yU2i8<%emUm(<3EG^~_iAp)@-~xRN4|<PowQAn<08c*){#E&n=FZT>v9?rN=#zqWXU#F<}9|_a&?^b'
'SN%+0Gj7u0$J}M(C26VnN|sn!{woO!1yV9ZP9870Cvq7Tz$xHqag&L#Pyp_kxWPAYNhM`Cgg?eRZmdirHY2UMir;zbWyJnsMD4rG'
'Z`h;4>l27fE8qoLFEdb}Qpj@cebtJ4k)^fP#`Eef%Owwz_lj@z@;bBPR4l-@GPzWHpMGlz{_F_`mKkWy#nO|oD|)TtfKI3OC&^JH'
'^e8z6i}@fqQkPGXQ)EmZB&XE$Bsr4(C&`hLdXgOJ?I+0*gFH%(^v9#*Nbf&MPLaiyijs!h0|p(wU3EQ4j;?wnAEmgk#4<Y0YWj~S'
'$&phJS?p6VFD16HwU@l=r6_q&o!agi%OU6lFxnI?^3<Xr4|V`0jQ1!T=wxxX)&)UYV8s@;C9A0DPC8yES9UCL%Xt-#tR-oyE!N%B'
'ljJCpmE<hauj0TVNpW&RNTMKq5*Uzi#P$-e0o};12ntGb_aRxz!Gh9VrLT-EX|tq`oIJ6Cg#@8kAO~YglMJ%uaubQJf~s92JRjyG'
'xDnP4ygPFRNq_TGwB4@;u11Fo=w<uCO4P~DOu}PXjS${lAG{3t!E%Bme&Xru6=|sOBk&e^$C8d3x0sK&SSF4-JuN(iBGTDmDKf`V'
'(6?tZs~o0xM@2E*t6Qa8hapW~or;A}SR+p*=|sF_fx9#b=XM8|lHIqJzqI(z-nGZYB~C%Yi=r_REq>T?s@8@zUphppZho=crAnqA'
'uP>xZx76c6C^ac+KWMpKQW91|9e7gRsZD;fbVuW`r)v%=f5I(%8U^Orw^+;}sT>6Nqj=^Gs(eocsp2bBRZiSGqan{lo?u`83aAX8'
'p&&|&%U(y4tV>-?PH9SA$2&CBnk3&O3p=!~wh$)L#h4bU9=|nS{;A(jZO<CM!4lt05g-**x<t##>&@A&5>nYR?F%4-a?-*$eD#5i'
'#kykSJ}fZMo!o8IkHyAI!niwIQR3>yXr-^0R1j~5L?wTbPPo)sN-|=Ll-nVXC!f8VKc<5i2b(eDV%)JU{g?}t;JEeZPi!o&ON=A0'
'(h_ey?mS=GOr4wpZk?5Hr<|*I&qaqRewBLwm`eQV2PMy{$@*BaGWW0p+FESnZX|JM4c}CX_uVy@Y0*nd>9g^>HFvnBcu_gpj)s3y'
'U1P~3fA_=XQseiwg_xC(Q<YbRw=F%Y{j9M;(s?p_N!u<DfJA|l3rxD%{IQc0rB~kk^M<0}=;WN}CSfWYIzewHH&HHJ&<G6Wf!KSv'
'B9(=eFWw39Ik!ty*rKp_V1`y+PPC(-BHmfVA>tb8sS>bND3&=DH_y_fy<WlBnNWM$)W@ZV;|7z*b!t~s%|~1-Z=@?C24py9bxWo7'
'h)HDZWHPPP<?AhGAn~hkbaM8akVueBD7;?exoccqu<Hw)ojBs|S*h5~O)6Mhv`bw56nDxK)DC5YTz_*nTaJtlqlsH4Dk#Spk&lpf'
'Bi5Gj)o%EH)?|8cQK0JXWj8rcivJe5eBRrM6|Wp)Cv736>i|mmJz`khUPcWLbSfTY(%wr+>#?3c&=z29#Ih*76bFqa)Gy?sXdA)-'
'lP+NI6lUr*dzdOo8rG)*o@`v~)I$0%Tip-Tm{Y5cPp%$iPDQbChlXa;QGh5Iad`MaiuJ|ShF|d4XgK+@`c$3faNk2G10U~Vz=DvB'
'hF+5^+qAe98!3$>YsB%I*B#Uj;znF3mYoV=eYw&|?>8VumJCu-kU%>T;noK9LJc*S_&t`g$!qL#Af!`#T^0i3ky0qxS30Dp<nQX('
'@gYZW{L~90UD_FW^Y<1LovTMKvhg|Yu!xy-B4p1a9+6Dp-HP2|hU|8+NyRj@tsW>Q+QBALF`ST`Qn|>4K~C1eiPz=o;!W>(K>{>A'
'PRA_OvRVij0os%?kOdmZhM&^Hg`EHoWJo2|zIk%mv`Lni)QjdB_tvsW)krDnygVe-=HjeKrI0u9yhS5rCFL^ZV<)^`e?>WMnVr<u'
'<7T?ABQu9rx^*sOQQf6z=ANM};Eoze2?-U^>DId-yvYOBZjKnM$cA-{44phNc1=r=IFtkDgj`>{5mb_JpDiwK58|W%48CcyJyOZd'
'^@{AG_8+vuBIa^llq!EAVrXvhq8m0T!56EQGf;@Drc<RNb=L;x%dnhH7Ef}$UP8R3|MNS@Yh$}OzEVQSwA*NZ8Cm?qh#llbzV=Rr'
'`Xj&Ko7_nm0#E==Krrp^ym99g0LW@>$=Qrs544$hb7G@sje9SAQ2v_;bGe_^agISUN(XeE`ALN8M05jfwe)zp#(!`k@@Xc?1$jxX'
'T%>Q|7#T+im9(9^UISYwKUdo?neSn{N3t9<wO8Qe;&mqzN)t$<3hF@_K_-%xzobRTTZ=$QQuE-yNj#)^F!Q?*9j_pp-z=*`(M58%'
'oct7qhy`Ax?6O(hV9}AuZRrHz#1#i1S%194A}6`FWKjNdo^cEGSE0i|TBSs0L7v-#`zB6NL?&-Q2gTv|i^zKFF$*yUW$a;=RF_#J'
'(*Fv>$F6bf0o#x(-i9rYyG(o{DPb8)J)-)uWmp^VD6xnP<MLolt}F^m{+{gO3}Uq?2PGyh(-}J3$c9Rl43ZTjbUm0E<QgPiQkuMJ'
'q-6$igKVYr#F8xa<@;1&1kzvn1HqQR47Guj4PI`29DW3qJZ~bPX#f`8WgiuHfUKx))ImHQvfTbR_ij)MkSd{TV?^#xW)_#J@hCA&'
'$c2oc_`8D3(hYq3E!CPxrO17DBdBM;Svy(dkD5cj#D$Nm$f;;EQgGHFdfH=E12(w5mSDUreo&ydLfi*FwjLorTY95;oF&<ZRi=&+'
'gkZTlFyWPon@)bG4tGbS*+2$rz1G~J7}3cK)k<WE3*|Hgf%>IHbL~h<4N{a{vMc5TI~(FF3)n&AfU|FuWt}Y78N3?VLSV3d^fGnw'
'rsdSLkQSRRlh(vmx=I2WtcF38$EqlXl_XDF4swnKL^C-pKmbm*YL~Ti$O~TaCJ)t_L2_cyV*zri_|rDKNhx(2a=*myEja<>Nx@0y'
'`)d$Hbif`JEW&ovJh6Uy5wx5E`h!e#A*)LfQ2XY3c^>O0$EpG6j>P9g*D6fvimi<?&kN2x-rhuP{&sc~C8RgdvvQSB?InzfTP~MF'
'mY5oh|Gp6H8{}1@7^{`!18vh~tRaZ<S}||paIucxv&#9=dkuppCg(F5s~5dU1po3`-CL845|ZPXEbVfQ+dkFACK8|UDs&>HQ{s2J'
'RV0zaL9fDae?ev+&Q>TQqq-zmL9Xv{r9xx4SQ{&CDX-tnvZRXU8+LrM>mIdeYxLSO%hHxsnD+&eau{^X407MD))WO(_&0SR3lJ{R'
'L?dklcH&LC6g<r~EiFjYY&NmDhcQVD8W>11jG}5!6if2ol#RGg+oAU*<0R*72iX!4a@C|kbO6oC11nUw_ljlLB8uy<o^ZW_2lrDY'
'&gj;GuUvuN`fHPi=+vKenrxlFx7>cY?G<PnHZiszUD(-5X{16_a>(l;{+>uLXbGI+aOEdL*2r6loyCv7Z`4K`tC}Pns+Vvxk@6%5'
'AY18@w2&l;rv>!#exlrqw@uD{87D2LPK%U*r}aqk%S9k#lr8gLdk`zhdGnoicCECiR**St3EZk%eyKS!a+|1Gu5$CjvUp1BXHiP*'
';ngp(loX;iPYb|XKU=O7{IoI7400P^G#6By3R;qUVdAKTpN?0uBg?n2ePx;TkqbX#$GT;YDRd;lh85%mr{K$iF>v9Pg+kZJI5kU6'
'`?Vu|db_BRV->X`{dY5Nb1FJbJSR^@|JxZ@J57Lz;gH*rdU7g}cO%tA?q~*eKb_j7+^P5mJaUdDkS~9@6v4{$e9&6tcO{2T{ata3'
'B-T@vi?|REfPN^X)2Sp)C`BbOLvA1zaiKV75qintjpJMvA@jDSYJXh1r9pXXe36X*<f|}|04XhvR<Gh%%iKx&Gbnn@048ixZQ67B'
'DH8UeW-R}PdkpXAR7D%p(oMuhamX@i);vd2EY!YOnXQz~*wl*xvmgsY;GdT`LT*WM$U}dZ;Y}__1mZr@hECjU4=pXkBOZ9m0eSbw'
'#4Fl$SQSCat|oUi?b!`Lu=e&4cFW-;ABB;?=?H3n=|8k5i}u?QHzoz47ocJ$PsCvx<ZPD7#j258+tjJR=W5S44u(_9yUN*AsV1)l'
'G9nfr>yoM7uT6;4;?g1Up-G2CWC-R46VP>BREqWrJc#sw!XtUugT_d=le=4XZqn7VYj`2Mo2)g0yBukejdGw#ldYAv=(p`u3nsuV'
'5V-!feY^|sCg<G@?FaxOt|YR|z<n)qyPV2e^>zTe#3X(L{7<cbS{+CXhq+KEqQ%fQJBUS6Wic!ny;v&6ZDIxOOd(Wv>afN@ZFN)h'
';atCw9Q*^i`bZ-9##k<dqLN(To1xzrnMp}(l7p!w$Q8{Cm{hl2_hPG((z&cNOTjc`J(A)6&1>61Uf89ctV5;exWxv~f?rGdeR*Y)'
'!U#IH6EV~L5uh5ZmE}#e?<5`q$0K`X&|ncs8Ra0GGbHxc58H*+q-;=%br6VAH5VD-N?=5#U`o1xB2*>Gj|%*=1{z4ZfQ%N<RZ3AQ'
'$mDQA@yKr*!7zAgFUycpS5**x$&~8kmv<f8tz{5HTPeay7Ni+2ib*TnbOBQh3so$#l^ygKe6YOl)s&5_<6w}9y{IDFEGawMLa65N'
'pl|65ZJ+oQq;jm?&`G~)qHHK6^3m2*hZx+;E#U!xL3Wo~d(e^lLD6iJmI*8cz$HpCRF*1<!wY`O4}LG*NRQ|za_3SrG_5P%&9NAu'
'3DpX!U>o|5#Q;mfX;N^kn7qzQw>*$6Ndk5?!%ZSF@xn+oLh%xTmdF`0o-ggpu{V{153mP0Z8Dl87D>Wfyhsup4B2jRcj;6`*NXxs'
'?He`rz;vbfg`^Tm-@6=Yf8-h$ZcokY(s5ZjW#(kDO$oZ9bHKTBkaY&_;=@pyH>wPV0yre+m4Hqg7h4HDC?PeSuE^ZuWyuA1(qN6Q'
'fVhQ}8F?7mX{5O#jZ0-+EKL8PG+l&4+2A*C=*XPcBbX>#)VoQTcgoNK)B;npNq_79oN!P9KP2+pB%WrvS3i{0(2<66pb48J3~n?;'
'2>B+;N;QrFC`Z{=Vn7IdrwqwK`yBg38uijG&>pmf)8`me?JIEMU9A`6Uff9%&ThIi3Q8Hw2K}C-Nr?J`IxVXv^Iy>!vAp(_AH?@S'
'(G9Z*z<YvRU!qlMX^wu^SV^~J$)2<u%QEgD<I7mr32=#v($X5(?}~c@>#tZj38HN7MW@t~gHF)(mhKR_7${i$*QLL9z|IQQmPdMj'
'fX|TLA<ah_Z$zmcEC9xGlG(hlLLem6wW}qdO4QEiDuwTpiPg;YUOtHg5)&D;VHfSV!3^k98Lk=PO>vsc{hXF|IZY-;pHu>-iEz6>'
'NGj2UkfbXqxx~9ri$=&M$+vp74aI0mxZ-6rM;v}N7k?LeiIQa%g5KZV3^I^UtYWofl&9hyz0eBDq?-JoZmA}BLLmG?v3d(Kq0J_^'
'UniIkdbfIvG$&Po&=Jz6<ldz@#47jYmpM{{LONNcz%oh`p$VyJYdwL)Q&dHmB@HRnqSxB7SKDCVT`oj2P}vUpHhnrN_M{p*f||Ev'
'v$1rAE&&w~UEVHLxQXGq?@28jT#CWnFn&R{*EAHb6mShNa7*}>9GTpL68eC;ES;$YHRRq_kSm#A{bu1NMe$N}`5|I3hFySb45}Fp'
'a*)8|cDzqDuriLEbkGIfk~6~P%2?qM8C?JmPdq`zRRMrr5HkZbC+HneM5j-8u)Ftq3QgLj%;bdJV-L|;q<pP|6aOOUMEM;JEK!k-'
'i0eC1B#1u%i8<6tBXvZAaB$d?^H`0%c{T-HH#mqmi*C^emI-LU9QW>zrlz5sNNZ{Xq_;y0Hz}t{u%V-u5XU`;;1$V{Y40FOgKQ|a'
'ZsP=qq+{F334v<s;1}0j2~m6@H=c)0M+tPaStrtLq;R61Ma~4Yrj9sUc`x9vR+2O<fNVH*&>*973i^<ilMB;s*gd)XmYE+B+R{BE'
'B~OA%3Tj7s2gs3J#nulBFJQaWBxSNe)LG?y1lh`u!=PPgg&<G3pO?3=*E7DEsv;Gjh6g>taXLL)mLKbx5y*I`d8atJdg2Bj5OfY>'
'f+&+PC{&Bp$PG0=6a1QXw+49vr=>HTOho>8>LN*z82Cg<^*)tFBK!?2A6m5IpjW#5WrIoM2DzV>ymW>k#17z`CJwU^qO5xpZ46bP'
'#qrgAuQm*q)EPas{K4rJM5H!ShP4Fvj+`W5Zh2(YkRL(yyz`cn%XS7zp3+pIQciAvUT3JA7O{9k;&g$MnNk}iX3&U><k+RNL>-%#'
'4$?)?8#GnSR<>!GAZOAX(u&LvXqWl~N&{9+mL-!tsfIxe`h2oPRK%>(Ni(RYZ%FNu`633DwhId)D<D_3(|0U^tJnLKK6y<n19c!m'
'*&tJ}BOYHEkz8&&z>uv-fG`xC1vd}U;4+^Zgf==atoG>UBm#yh+MBd)`vC4>VlJ13=lRl`v<Tx!Y+TI<b76Hmxoq3&?Q4hfw$dHY'
'{AqS@g*Kuj2k3{B1_E-s8Su9-b>e4&kP#?<z`!~k>Z%`YA(lX|RLd9L?As9!_z3_>*e&wnA*9oCn+%MT9-J4VPqJJ-$RdgXkQ%Z}'
'TAWEidMPO{y;F1%45Ut54C`&8^yoRrWE1ILtzf=_ik)gyePvDB?c<r#4iJk&hB(K0PZFJHhJ~Ie;~9+(bSZpt0OR%+;WT{C&Xki_'
'`?A<?9MEVuxs#e69ycij=Dfwd<<$V+pJ;SxqqxaFX$l5f5CYt#Sl58G8reoUH4#6NN+lkkaz+s?x)(slU@Ff9y-PLyQUK&g34~CS'
'N`22XXOgDGd;^&Ix_uGU2k~o}CfM3l(xgoZ2DRa+^%gA}+x(7Ax{t`}HhSQ8;f#<vWRyj;Ok@l6buBfk<~1z3dk!R&bj}Ebw#cCU'
'2sVm^9sORe7cIcp<zl4ZXmKmvn9d^MleTcAHiZmpLfn|U;Khv{p($D~E8*Dl(t+hIswu?Ok#Zsni784Hqlrc1?i493(ap{BHS44z'
'tMmw|ai%$i#BB3Zeyz)7GLQO)kx~tT2?-$0C>|Fx6LZc`$eU)QU+XZ%a#WInlq^#}eC>rK6~+s<K<^Rz2;P7sH|`Or8;91PWE5UH'
'k&e8hxJ#iDuLvapLRr2-k!dxQcv0Y0?A0zEH^2r;O1+JM_$xqx)Aa&~dIXVRxh&U?_gX<pji6UAhk{yZ_b!!&6@%AiMhZH$<r7K('
'PrL#ka<zzFlF_({YhKZ(b?!^7I>l^1IvDLCX@PiBEzDLq(k84RZ$@ikMrGO~@L+lu>Yjp816m)wI)JV9F7kG4sz@~Upp7#Pk2ENU'
'G~!dqWyVZNHun5z1FDY;92Nsfgc@FF3-YuBN(~f0ncC>#5eu;dF*}$(*RI7{E0P_7mFRN6O+Wi}8Yu9B!2G4?`pG2d8wOmluImO$'
'3kuZ?&>>j^oELPOW2K{~O`xnbdXQ+yAS)_<Aqy3~5XDMCZ~ZfLU*wVv+DT{j3bJA9s|6%|N3>sxA^F6hEg7Qlu4V%lY9Rcu*I{~!'
'byX-1NO+DwPoifjzeu#{J!OGrboe|rmKHG3jKl*ORPZUI;Ra3ha5;(!fGv_L35(VrDJsy%h4kJI%R_mZe?~D^21H2EHzi?RZ{vYx'
'iB=(y%-Cdt4>40L9jTUMgH9*QSZ{k$r_V=!pkpuXd%3lJDqcy<g__Y>gj9o^Hh5NRaT*r$(!asb7y1C5jspr~>VM$>-v+XNTBvYK'
'>9?6X`i026F;74|Nj%tZdlBY}08O3<?Ot*J6N6gji7usb>G0A<o<MF44{-rSD5xa20opepA|kUnHdJjhT_UKR$dt;Dwa~>&O;}7G'
'(ncl8#Ki$p%O^XV$da@kl`)XP*y~j(VGK%J-h)KvF&!t?nN&l(DLlUGd@7G8A8+7+D62Av<UI=tvY0F_$#KOLDKPP39_hAXh<Ik0'
'xS|11X(@Gj(SV3Xivx`^OiLYBBv|vb?{69^w3CV_NjL1%&EGJ-IyMrd)`)q?s6nxomVF|*Ga{M5$q>R~(g`xtM++EiqS^=?#lr{F'
'irodlGpOy*Gd%s)(#I&5VXX%z%mN4uI7G{ng2cA_^fi-a)H#atlz0h@X%CqwWNFEgeSGtHF-U>53oydw)JZkfCRORERy}v<3NFD='
'+Ynx4>rm<6kj~#g@OSaI07;-nGnZ2gGTM1%ym@kvr1TS!&7l^{HV^vrKxCh>(>UQD*PcY7PQSbi4Xf>>v~+00;!T<SX+06^P!}kP'
'#XvNSVe%~_F_!>Y(|bh`XP#pQ>`A9r0kFFKVoLCg_N9SPr!>!<cTup~2R*%%@ta>;Nha!m<$J*`er<cvr4ICmK1AP1$yBq6!LwVu'
'?-MViaG5(LE|K9q>LZ_)eOnqysbm^4TL-+(V4SKfi6bXlbSOC^VZ-23Cl|{lki3#hpZqwiI%U(*CJQ`c4Inq|GcRnty~$UHq@puH'
'0P3ulQ|Vb+fZEC1I{#3xl8uxcfq|IL!}9jUY>6TP>6}wyw~Q6iWL?#=rwlE0I(6$!G|NU0=ay3(veXX(a?lQ$*RyE;WY?q({F!*H'
'!xTH?oMq(vE><Q09t<dD1Fkys3F|jT;)(6N?>Kw!x3$1DvlNHAY?U;;(oVR1B~~=jNwwU_xMaWcYV_hsT}W0I{l`x3<|9k3Q%<P|'
'@tdugTU^!w9RgmAC(8I*JEY<@M!@<hEU@jFgt5%;j18n!fMa3&Zpkh!R_`I)l<H=#t&4H7JZVVQ2qG;gXi6G5P7y6z%dMPM1s*mD'
'+!svw#!|kd@0r`~x9F&Bz~EIXX(!ixc#PKcNxMn)oui6kGoCYMEceie!$RZ4U|@h-t`SGW0A<iI%Lc#?r&~9bn2t%d2xQzGRkuib'
'OvE?c>*v8m<GN6l+HrqS%8Y&_d@*de(@DPX0vN(F{yWsUb-t4ex3;C-f}Sli$pk2AkTPB4$oaFTb=teYn>ckDauttA9ySBz{Vt1|'
'D+46tCSZm0a(bar35yEGIrT6uVnQ21DYMsXCX=t8h7|w;((eT+N^u|3zKcX49h3QZ>lOvRtU1C^<0Q)CKKLTK8)ejrm*?CCJQq;v'
'X3p|H9%;5l;bLKsV$}`k-N}sMs3@iiL?ETO9EVJ@HmEc)YTlo^7s+Yrx(q?*Ax_^G`_eE6P%b$`Rp7e^O*To<P3K^1BbF2m0Bkzw'
'?7LG9z-zth;DBcsc3O!6OVF)Nw`}TRX-}Gik;&4~(_c$s!6xIuPOFu<cCH4_5Fd0KELu-rS+>q!ZUYuOS8H;2IzHJThpNDn4&deV'
'VTJZg7)7efS(&b2WOsI}$lTRib3+0uNS9;ZIaaSonMH%}q*~^iCS#$EAn`+w;b~HXZ0K~x@=&GN#cwVHFzD<9RY`kJkQKJ!97*95'
'D8vSvOD*=$)2u7PRaGVDiYv)zL}nj%pO}lQ-6>b2Gc6_U^kO++u##jMPZR>Z8t{a1e}%3W7v^g14A@oL!Vs^ZTXv05DJ_MyC0wX>'
'Qd$XQ$T(&0Y#q<mDnHtp>EaK?U#CY86`8I=sF*t`mIZK;@fbVqO%Oubed66<B%MyN9Iwenl%#&?6hY+QadQdJDW>JqI!*Y%+z@=4'
'70)G2B~KV@0Ae%VsoOXj#@)zq(9r}FTY+8dNS`S;a@A59U9&c`9||RjxO&pt$arePMc<fykU@!1fKPS!%DZLQL48dIr?|n_ngP-#'
'mPZ5?HyKA!$^oJ|7T@3L1?UHLE(&;Qy6bAa)#Q&l83sCweT6a%<eJ!GN|N{XOy?m{JBW{KoT<zLFG2y6y${V{QyV})%OhFdP@Ao1'
'8eGn3rs0FT=#EaNwQ1@KPoCN}B|c0F<3Rk*bC}<sDt;nt<jb~MG>j|RD5_lI_+=;bdnyAYsYVF(H0%$8NOrGGHxv~EVravZb#2>z'
'm<*9fOlGCwP8!&6F7q+ziUa#WyQ^<G-H!GJ46=ng9N$v`-=J6;V>m}}97ck8gO(b(O?kS?z(|l4v`RHufq3cy(J)Z5iHw8q3^@@>'
'Va1TfV+MU&n=bP?tW(zm1ghrR0oF%;)CSP_ADX2c1_^Vfp@*uX_s%*)Etx90^PS%W5QGYoj8QE+9)RF=P{%f4IuCzcS)oP4e3vfl'
'J`5f*x(%>Lv)&Td4pims@DvsnT1k90ROKaZIuzi?KslUTtp{NFB$3l@k*!PJqF$-A#78YWs#DCs*bAch#iX>j`C>a61v9A3ZI@~5'
'RnG@^n}&k9QJP1G#O^d6WU?uJ*N7Uiev4q<GU3am$@<%i_1tlL{ly<l0-CJWVx9t@wMb59`H2|~&C2n<IW`l>a6=3w&h9HWoBor)'
'2+NplFRN$ke(#2l1As?kj+3`>aRb;C(*pA8elMg~CeC<q(YBmXIwQtV`>qJ+ey{M$BCQdcjf@f3Fyt2)$95goY>E)gy%e#i0LIOy'
'ecPun;|JTHV=c?-ZDf08&5BDDDJEt_=~_8ch{GWRr^a%UL@Ff$WfD&)25T@`+YK{Vi$$$ITTQV>yf2g2sdsR4Gl!Z1YeC%)ICC0T'
'2I!d=Q*~0L@-cU;W4)*~Vgc4#t^{d=7h@S<Plm8YI0*uS;&`HCOOH<;Bhm_=tytfu*$DUG4Vr-lMD}Qot3gM8>6|d+cXp)&Vxs~o'
'rjHfGMXY96I+0*PZe(@$8o<W6Cn%N_dqt4K6gX|#AVT(y?FMi`IU1tEm1eUl=C-;ak`W>bpjz6eQq_>7ahkWXwcDe=C@0YZpW{8P'
'*^tiRZGA++wZrB%FbaY$&E=6PAP)I;%|13oYqGzltYA}ED;}`PMIpDAHK%G$a9^f7(4aUfc?@vMri`4t;n0Gzrdr{zIcWhUpk!JK'
'fsHRvW^Irxmo;S$ZS0}U+OUtPOd42rFeiQb0GbKTS06jBCIOBk*6DXnvF=G%CO%O%phf5d;F--n<58*bxXVPZKK?>EU*Jh@>*&>Q'
'){{?hz(aLf@<{^V7EvYj=V7A8N%0dv`<t7^!F?#4r4HY(CLPq6oJG2|^blfe0LPJ$Ye`?TpZhMR_$Q++sI&%|qnY$pB?`uI>=p{?'
'SQi5mDBn1lej`A*tJ<tU-w<pNiiQ#|l{@F|jRn;^(=;CT6I9Fx(G^lRGs847AbO_@DWBGRU2mVb0x6xGOdT&Vtw!;H^n>pQ-S@Px'
'ighdT_KwRZ-zR{VP;4bKf{Do4x~v#qR{UUq%8;hzn>rIG<nRqh87jw|>?W4<t7!noQA;#{rHEM!`6BKj<wC%54yL2K`3#YD&$bW_'
'Ns%R<VX?#XPW~xp<uRdDA5+6Nvyw`=UULTp4f?Q|k*%ln09?g-U+MbSwfbF<EkW6NPx*nT|IT1}1e`STNZ7S<e`aSTn+^kdKwTGi'
'Fje>kU>GP~_)8k5N=j}}*U!sMdbj+7&G1R2U}umGA<+%6Da9LyK#wsqCh6^;*~72CtW$?dFO!5L3hE>g7|=%YMcm-8XpI}o5@ZHI'
'^39f02PS}|<aE?z_NfHLzRbaJJ@=TIO0aF%4VLIMI_5KdfE3Lp034BzJYxnn=-Fn&sysoQtjS8Imc&XulZdmm@>iRTMek^K9XHHg'
'1FB5`>3r|#a;M_R<h<0Udjf!W@IR3jK1}DUsN?fycz_B>XOpEMGtyiy4cdz)BOAT!<y4C2U{|Y6`f%0&p+ib!GfD0S8iSw@oGkNi'
'>5cW5Yc>rP)HH>r(wyx^x9MN#Xe*9*&Q|{ubRGkbq-jcUBj}ul3&CtQsW-njby>nlAmXjZb`G1bNNQIv-E(B;Wu+LPoeWa5<HhMc'
'1;W%&3*#QiV0a1;E-Yy-&UIs0X{j6h0+gHQ4y@-M@KsILtl^5&y6$DP&_R<A(fMgHX0)Hko|%ijf0Jft##%{G7zpmS27OE)!J_A2'
'hTfyYzUclS+o&4{^AeH)V#9CQtM4EiCIj|ja!7acPdohr?Z~vxQo=6MH=h}72Yv*{#TQ84cThkeUm^Z;CSexLkcH|Nz)rWK^vGKi'
'oC0@*+806#!61bLq-@9XFh^-&R%O#}qS^Z4X-_8i5Z^4y)(_8gCuVGtDD?1>e)vT-ht3-Q39`ixr57v9RrkSYlc(~AvrR9i=c#Cu'
'UlfX}^*TAN*kF&02f<W>xRfDN<|4>&m)e4i_N5a{?xYPSaWZZ*?a7@Krc3Bli~+MJ08t8loNuhB{-A#dxLpxWN+N^8E}7H3J!YV*'
'UgD|X)Ut`moigzjt)gPHY)+Q1j$s{}IE1f*rs;n0B=?2twuzM2ZKO9J>>T?+654$my7Pg=iOVY3EO$xi&*!}<pD^;-H@X64wc0Wr'
'RDM`A=ocHSI+*J@orsA~jLTX8aNSw4wtW<y6pq0mea$pae$sBf8_i-7zGsv<ZeN6tpfU|BcgNpDs)^6y0KHE>n>1Ss{nd}tLlZjX'
'-<9z+Y+zI%oIQc=eXce5OHe4_zXARb$vTyBM~oloJj?fy&i9YHMqJrHZCDH9`1~kW4c7DyYg16|J$tYZT#spgiy5M%(tT@WUIE$R'
'MG(RdKMP<fgM{T|08*|&Hbn<wZWxFmHrPhxv1Ro8+khmegTG@UheWfksI|&flg}XIiTiCC2`8KMfjpv*J={_`NOXT@!|P7c@lFO$'
'WP@rLQ&7UG1oKyISUxS$-Seh%Tgr3LTR@N8@(lDO^@2U_He4))RFQe1Xi))8Dc<qD-NTY>vNfFeazkWe0t`IOh?rGkx6Ux6Wnb8p'
'bjPtBR32`GIC2L!twcZzCQm!Xd_kwu_s$Gm%bZ6EQabpxilut2tJlpZ(*j7ib?T#tVRN$gQ!x2(0-SO(*?pY91a!3Dn>3P)l>Rz1'
'IQ(sxFF<Z>Q4L^Xc+|J^$we((^UGJO@JK^$%EY%87h9=|t_FTl{K#ZEUY0&X9HqzZt!aU(Y@Cg<cXOflCauXZfWc_x6y(#M&v#T4'
'Reyg;(^eGofc?@?;A9KXDs=>EsqSbjv<e_iE0#xGxj?kxX@FKCbPaNWQ8xLcNso;e>>EfS#$SMQPf-C_&HB6wcCTY({M{`ZFszLa'
'Rn+1plq`Yr$t*I?)z{Yz3W6$S65Wg=>x{Lv=~L8(JP2a$0(OM&M$o@AoT~Vi0A8^*bM8E<VeA5q8$&w*Tg1zlkHu$s89l?-9~{A8'
'xVT~ScuDU0%iv_4BqKMDlNpr!<k3tflkT+RV!EuQa+tiU;Bo|+Qd(v#t_=%5#Az0uiMEr1LQpHYR<JvaYA6A(K&NTT=w+EPvMitR'
'3$z2+d(<!vi}ZFPLMfzza*BJ?OiG;vY`EN4m&a+LBBRAAWR-h0T3@?FLuX?wkV87~esLis4`TXwa|Q?{;ItInM${a^0-q84e01)X'
'x1>5>R`AEYYCDd6lku)h1?M}dZpo!<nEF<66c|wy5E3~9HlzT2@Vp2T?!ZR{w4ddSfrDyaAK<%MHU>DHflW+9iH0l};cQ?_k~Q6S'
')G+9^5oAy{ax(~#qh!CSJ~o_f#<jN6gUk#eJRs)4rRmCIpC%Ae2*8UXn%g!Dw9?o{m3J)nPj|77MhdF*3)d248^vL*@^qzNax?Tg'
'31ntrjv&)zuxuXk=F7MNpqY5fFfb5!Pj%S12=bK!*siyXWE=KC3y<}X@4Vt{WCUMK)#WQR1nkZXOo8ak+-R0escx@r4g}?TbYF?u'
'zs-TLZn*^D(iPD@-*&Ku0X`P)cQEX$&Fut`)&t2yV>!&1OoiMH!NnolpVDa>@?*D8n1FR%_<9izGq-_BBMK1s!m~3lGa6`jvk#wv'
'2XZoQ4(&@|2^r|%o64+C15_|wD+m99R-nSp)KxyE=`X{e;H1kEXl=e3>tw5$Gk&g-r*~bur%g8EWA%-`u;5i`0Gt0<v6zto-^ea%'
'VzWH?%Dzz)pu&S55n(YfqS}0Qrcw7D3}S5w^70rgl}Tebxuc-61y?czu0)t5ffwT6Y@hDvFiHXl&Itvm`W-T%6az_UZKMS}$W{xq'
'*@v0-n80Ku!>|-<s3a1cK`#UfgD=Hd|8@#Gr^7HahNI*ZI3$KXH1hv2eP890hYh3$8mJ(n2bsDEbEB!^UDb64GvJM$p|ok<%K;72'
'QfKKD=RupyfX^^Ml#>Q_axqkd-n1|TChkGxGtsz2lHmq0%oC4^@%MD>MOrKyFa#schg6v&>QbBy88Sdt(G)>FEHGiqa=Re5=;T;Y'
'W+T$K`F41SjQpG}aA;`odE(670O-WSy`e+gR~d~K5nwi)3Bv>V@(qKk`hAAAdQ1!PfuDLLz|=}y6!OLLfl6|o0?0$4!z?boQM<he'
'!N=lA*?@p%GXmwqe&XUT`Zqc*y{o`%ljRuzTp6jIA_oJ$6Q^5;&xy`4?*nYw7oW~0Eg}OIPcU`Q8cz>a%W)@~3PA!8YJ)Ql2pM<~'
'sz>?_g@fJVok@|w>{L{#X5S}l0y|*;d~oD$cP$1^tiX9Wq8|JRR3w||+4O}Q*Z^X|L0Hzd2cAEkERR)3KqZkv!$|iDgLy@ir<-*~'
')}T*33VNA<Yo?G&a2|!0P7DLSM%=%G%%vBbTo_~FgMJ2`RO-Hyw)~)TfBU#_Hn{A)9&na+)8@H(N4C+yp#x2uz}bo`CK_WI-`G%{'
'(gr)E9>mCGi6ocut=i&+lNtr3Lm8>ulcDdTp~i4#0$K`-V~o+1_9>YWkL?C`pm1eS)R6FMGc&uXD}V|8p0Ml>pCIYYdLY8K@ojeI'
'J|brXdbz|t$OPfM%Qa2lMm`?Aaf1w1S($bh4+dmGFAk`g7R66;5ac1@D{8;%gMJY0j3fZ#c-g_M76X!Lha>GCf52`r+$9nCW1)j?'
'K|Nh5Hk9+qj9l6Y;@+AC<tW5DCzI9cGUN!e17krlY0HKLG4!;zdmo#LsfE*pU*_FT3z{p9Mrm8qM$o&V_y8U&ZX8!q`9e>#KDj|U'
'AT%IAiB2)1*(X6Fxol$us(t%e>_dw~Tn{3GA%@vbw_moUKqZfgge~Rgt5f#pAmH8|9D~(?@%j4>g+&>OFtL#buAXGD=>iyZ+;wYO'
'NkM0p7SntNt#pxhvGD>71CocjSx-P!t*xY3L5xvCk-@h40`xD?(8I9YK+{^kNwPGj7^Gd%Y6hBX)&a@TJkNS$gA^p(6vlJXOcHdu'
'k<bcz*=V`YZr}k3Rwz{QrBtse<z_KAUGRK2bw_eP(_BJ=8xS<j&EXMHv}YO#l`I>}9QUtQXn++!v5t^+>h^rZ4Cj#_<rzCfRf6HY'
'w6^a0LGCXb(8CNpdf|f1B=iAZpVqMys*2jZHSCgD=geZ?h{@0VDm;M^_-RVxI02vlnC#sH5zQzAo4-O%hsMu%FulJFgke-|{@9-0'
'{5zJ`XxGA4Fw0<?FM~*2)zA#x#hi5@`aTCN`*?x^LJ)mj0#0o62?nj)eENiPUF;6?35f4ed-lngpaY-Z^tF%-n(bb{&lr2XD`<s_'
'Ik#_z6h6B*a}Icn4KASExNQpaPAd*^^2rr4vLscnOLGd=eDjrzI)TCcgH06T%M{{&(quu$KUoG3BIk9b0^c?t$P4ph0_Wds!XRHW'
'u(6JjAI?;lH_bW4di47xpB5R=W)#80E?RlH(_K!iP2x1xNmh+IWj09LJzYjDkdn?;>Q0v#C^HkYEhfK_#|W4`d3_>kB;N3Jf!1f*'
'9I)tZ`y5mzw^8|EgYxBZ#vl}&Fmlmgl<!@pO<9oq5OI6$%*G&OlxH>g&{aL%zLG&4O@jJrP3pl+Qqx&&t8)dJ%#P*H4HXk>ET)s?'
'H_9ls5-lAz*?@4$+K+*6#@el0jIrYMc}XZ@C#!*hX?i#<i9v1*nB@kU54PPl2K!)-jWJ}fQCJ#!#rVL)J_AJ~*w5B0Mxu@?OSXJM'
'^gVEZQcoRB+PF;^okTl5yu)yb0m$HE?k{SM&5Cp@9DsfpoIxAZNg{<rr5(6I!V#rvc*#s_BH^6*(DmH|J~s7Hnu(of0t2-x;H&oO'
'J11M`0(~Dk@D>#Un>Bz#*_QERNGziUBm|wHS20MKE4j6RD!`E2=PNw?%T{=!6n8#2*II}UMYaxn(HfjnR7)9v`C9nrR!Q&Ig`nI-'
'6FAONv#HHNr!kIE15DuB0TKmdZZn<|zG+%Hd<BY2q<qO8FbgualIjxklqeyej#a0x^0W=)^}*7Bh#nW<X)XS=R`Us5>q3q;7c!0v'
'Hl}$XY6Fy~02DB=f#%eE+BT)v#>j#jX0&+Ft93%sww<kxe*XZX9S_|=-ZMuSM!KGlD+2AOUp({~ZG%*CEz+`Ss&S`m9V84oU|3}6'
't!0x@NLD6hDFjB2!KRiYBp|n`j?sMsa)cnTkP&3kaP;t4eHtHkF+w$NgU}*te5(xT!@Zp7ev*kE6PQEv<zSpEV1`Wd#>YO$I9Hq^'
'KFebRqJn;Am~vp~%-akEnoW)h&?+X7#BvM{KpLF^!y|-$S<!9S$8VS;9ed0mQ94BIBc=Nu7V<+(NCO~vr&v1%8(Y`u9U37IHu<-a'
'M?_W#se*1}V+`xtE!qkCd|6q6`cLbD0p>G9<QtfSi_#f8uAc_pqd!@v*807k`SW}%brJ52@cfw?LAMOEd29OMK$1T)`hXd5LStt('
'{oz*P!W9U+!^DS5cBk@T>AXT&F!6yw5Oll`%#I(EjeJ<-keb!*;ygA<gG#(X`+fc(lbVN@32g!2Mt_z;{b;+))B{?O!JlNj=D|lN'
'OOWmJ1|%6Qzi^wpC}{ypqtScbt1WU~XceB|09s^)MgXb|RIZ{*KmwnDn$N#8xPFH7$531*jPOZc!^Eth_n+GB!U}GiC%{oO16l_I'
'Z~O2f`BQQf?M4qafdcyk2OxtHK9Fw3TcRC=Aw4<xkKqv%m?{NqlJZU-)+EJvB6-dqYSgl&%(FQ_p-A`HunF2q$QI3-9c7I-0w{S+'
'`_@Sg^Gm7|7tEkqiBH}HU9Y?O5@e^+5MJA!XHcwc&>-dx86gQuBN*&Klkwd(!b`qnWi!-zG};luc~zd^Q~D@QYg_lc#Dq$1kG@St'
'+%Chs$V(DaU9wG}WEdBp+wqM=VbgpCV1TZY+dsz~TD>4OByDrVTZMtMd@O(={`9K1ORwbUH*!J~aomN;RbZH@G)UN7bZp=T+#rs^'
'S&TNbWM44{dBMrlfEwGtjm3C2z6(Wh%gNQgE!^!Zv((j{Y~KyHFRn37>9$l`;}zKf{P#&4XN^BtOMs!VGD8XdMCh=#L4Ek9d{%44'
'4`{@;d<&<`kO^NAok~#1VpuuHH4)(4mu344i6iD{$0M*A%(121)1y_F=6-5lnCfmF=kER#>jMHfDTOZc&a|=kgGFwDjzNn{a$-&0'
'z^R+s`ebNo(1#)5P1doI!$aO;Ej5kL{L&(U`x(z3rjp3G0!iC5Ud}!XT4^s#fRa}<_R(vR^C^lJMkLf&>=~{Drib3s9)PW4?Gt>p'
'tI?9{BZ~5wD`B{C`*QGwaM)l8yf`4XeDNqahWMYa#-pAY?i78fAo({167q}K;uUmymAmCYK;YdrS)lpWpM5?odD~p;aq3CbFe9tP'
'NC2BKN@52vkYOw04}h*oMUzM*%@cnhA#Py40UyyE8lALe!EDfnLUcYV6o05MQkx`=nF(KSH?2*)7AMen&P4B^!(yGpSR!JJcf;AI'
'E#E#rlA^5_fIvoF;bpatLMlD6ud_bzA~;adV`^=()YXY0#j5dxX0Z*qL|Q3Fbp5U~`o*S<uwf&bUWZ{7X<;sOD1OjMlUlbYRl9nd'
'TT#cvnS9b40Dg>4;Hz*Hj)A>(A1h*X`<x#b(M?N4EOT3fhZvZ)krjCOVg+6jC=1lEf*Yrw;_RtCC(9!R9l&n4l1w33j+qUn>k@E@'
'Wep3L&hnWmLrNvLJLAE=@<b^JMRcLz#cG;#<$$^GfyD!PW?#tR5V5WIHufRnZi5dPZ5j%H+ZZ(9F9abo8tTEY{8ZDu&AIqcG<q!Z'
'erU&NwzYH-!~VK;fwXA0wU3xn#>e}N${%1xn-sUEeOfz^ht&p$TLHp8s~rhQK8$H&iAm!UcST#5Ug<^Vq*49LGrG6L)qLCvl|>vH'
'J+e&yAYx<0*uD;m$lC@Ukx8V1V@GEj0KaJ;KV*bMbnM#rv0`lv6fdLAshWF|a1{8)xli)59<Y7lbf7nt;z4wES@x6$OZ#ql`q#hy'
'@Baf`wLp^'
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
