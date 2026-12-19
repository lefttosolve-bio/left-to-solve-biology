"""Certificate program: a rigorous lower bound on the critical rate of the contact process on Z^2.

The nearest-neighbour contact process (SIS epidemic) on Z^2: each infected site
recovers at rate 1 and each healthy site i becomes infected at rate lambda times
its number of infected neighbours.  This program checks, in exact integer
arithmetic only, a finite linear-programme dual certificate that the upper
invariant measure at rate lambda = P/Q has density 0.  By self-duality, the
process dies out at rate P/Q, hence lambda_c(Z^2) >= P/Q.

The argument (see README.md): let mu be the upper invariant measure at rate
lambda = P/Q, u[A] = mu(some site of A is infected), rho = u[{0}].  For finite
non-empty B, stationarity of h_B(x) = 1[x has an infected site in B] gives

    H_B := Q sum_{x in B} (u[B-x] - u[B])
           + P sum_{x in B} sum_{y ~ x, y not in B} (u[B+y] - u[B]) = 0 ;

for disjoint A, T with T non-empty, inclusion-exclusion gives
    g_{A,T} := mu(A healthy, T infected) = sum_{R subset T} (-1)^(|R|+1) u[A+R] >= 0 ;
and 0 <= u[A] <= |A| rho.

The data below are integer multipliers f_B (any sign) for sets B inside S, and
integer multipliers a_k > 0 for pairs (A_k, T_k) inside windows S + {y}.  The
program expands  s = sum_B f_B H_B + sum_k a_k g_{A_k,T_k} = sum_c s_c u[c]
exactly (all classes c of finite sets modulo translations and the 8 lattice
symmetries), and checks

    Gamma := s_{one site} + sum_{c != one site, s_c > 0} s_c |c| < 0 .

Since s >= 0 for mu, and s <= Gamma rho because u[A] <= |A| rho and u >= 0,
rho = 0 follows.  Only the signs and the value of Gamma are checked; no
floating point enters.
"""
import sys, zlib, base64
import math
import numpy as np

P, Q = 3892, 10000
S = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1), (2, 2), (2, 3)]
EXTRA = [(-1, 0), (-1, 1), (0, -1), (1, -1)]
A_UNIT = 2048
F_DATA = (
    "c-lRh+mYos3`0}t1a6h6xAISH4*<`8jjOLMkrW7m)YRW;uijt(t2*QEHhKKrIodiry*AD&{d)G~SDxlMug>56t99;r<8SaZ=DYW={??mq-"
    "s0(3bM@1=9&g=OO~3!nymxi~e%joVkN@`Muf6fq4_~#zQ_aSY`C8xV*R}RJUS_;={aSyk-dlQY4QxE`Z_E6>pB$;ZFj|fre(Z9jWBj?Br(3IEc"
    "{KWD!GTM^_wE@>A(;E%3|{hSoqoJU+oK$WU!S*aTUFKiJa%cmb;el!Bc?8!KU=+Sm#g2kSAsL<z{By^wbm}ol}W$R@7P_(@vA#eE5H5T?DnzP0"
    "3-b7thU$mUw6&fY~Wq(D(1~w>^r;?FV?Vs1h{q|f0xHvtD0Zv9Bymgbqo%&*~JAIYI}z}PQxngweV~<LPVTd3u_hL-"
    "&vgX7A$_NkM{<DWs|)p&R+-gTw;3?yf$BToxH5??L5p|a=$-"
    "Z&_+b!wQcur!`5a)*4ae!I+$;)?H7bTxe6{8F?)J*fLqR9FLKUcN%5QaanADN&e?NPd)x~q{|;e3b5yXj?r2Br5CGy~7=woKMi%e9YUnnO)GJm"
    "WtID?De%bFC+3d58=P~D-@5xJjT#n}11S%ls+@2lppouh)xh&a_7hmVhtqpr4G22Rp-"
    "0uAb<}T+CK<&H7L=GV_X^q_)4wm9|zuY{>8}GrtM(<plNYidZp|w-91_|Bm=vGMd>pioM<KEUv^4$Y!#tv-TJ14koMGEIpuqFu%tA(e|m%*y#j"
    "eZ>59rKunI1=xqh}jvEeL0FG)xJ*34kFib9PV4KJ2usUQXoIqEuRoE26sswPA@3lXSBETD|vK$=mfJrgXj0U{FRLZ`?goF38J1OrI;w(ptk!gC"
    "g&JHj0W|r0CcZmw(7)d-I*j90Tb2%^-uu_n#n^FaqpmDk_!8URmcT%DwgiO<jesWL$(}<*M~-"
    "2&WQz}A;=#Bh(CPy4KGZLID6%H@t)BGi_GL4xwX1hr6OdX-(}sW^@XdIqq<#urN4pBW@^LN{T!UvM}?YuAJ-"
    "J<C>aN1aTYm00{<MbQ&?cm#WqsjUto5{Ue@3Y{$;tNO{`NmIPJB(9B=R8GS)%#IC1(xtcJ*g%1sqyGk~|ng`N8bO3>=I7evmc3?=T$;pvoJbnr"
    "0A08N2gQ#$Cunk2aDSyGe|<1;B>-"
    "L)?Ve5a41<83)<U`DEit0tuvc*PbGQfxlJ)$c8iMYW3qrXCxWoNNpL2q$$2$YYHSRX7YmNFsQdgKEtZ<bAUbfJ4ma5661;zbNsPH76Q0?^Q?jR"
    "{mh?MI#69NZP`;WVRgyIFN<|%N8bpSNE)>&OW!tTxyDwg5rYV-hYVQ9BW8!%@^w1QW>i7SmXqRr*{md%y*Z*iPMx{*+ht%1BYLHYwVC%BLH9zI"
    "6J5SV#hDC-"
    "3gAVwdDwx_}D~S*tfn&^)D?@J3DmVsol!}mHZeX+Ky4(=qXrw2T{n6S4p!49JLC`{2XOY6Y({(3ZMJ%9+_0j;swDFG1Lg8Lpli5a~h&QDw*Hwa"
    "WFo=r-GwU4Xl4UZ(v0ZC<cffDAON^7Mwsz{Eu2N`5DOl7RlM-B$dEn0r%4Yh1EvV25e)W!{-"
    "X>P}S3)!#Lo}VHQ}dZiXe{NMfKFosbQ>_aQ*UGw5bL&dBbfFNUqB>QG^feLNdRJi4)xqlIX2MHOzJKbT++^(x1uT|%`-xQb|-"
    "%5;Smv$oWL3?ze|aWMK2*Glg8cWf5O-"
    "_ZW}604$4fjHC`QsDH>R9)fy>M?@jB~#uLQnepdK`Mk~#1$40YvEok{Y}Ny4AuUm@U9aBZn<~Ftqv&cRwtuVr70=L`%NXQK|w;d8upKJj95%%M"
    "F=@tc5C~|JtR6-Z$vzPT=RPu0xj7N$g25C$XZsu$h@)^BYmDJf--Ug;*0Jv#7ik?zoqsAusdKQ`&CnUG)&g$-"
    "Fq#|G1D!_dK7Msb#RyvZ}%djMLZx1*NklxkZyzv7(V=RN{leX3?NWitoA}KXN6`|4(#hdh@e(ct<c;>U9cYRiJ=rO0o#&9@G6Ip^-"
    "=M98q%=Nb^@_V22*9bsQ~{W{s=_UD##?7Nq-!?DQGi^P7;P{#_RtUfM{OW`B6PxC^>F(zDs?Wli#L<J?Q~Q89!>9cH#mLCqf{_{g5)h{2J-"
    "UDeDZN0FZ<m;1<(-q{NdFw^HI^<YmbrHg%Z${<l9^wYo>q*Yc<E1eGrQN;xqw#suES^ns3R6(Itm-dF6QKHyIEQ>*k54qRb3U;?6{r%veIn!qu"
    "01jvii9d1h>T^xc5AX5@%vXAPRPuX{wc`&4XZ5u+wwO$!IqGxBg`hqg|Y2XMs;n&rJ_zC_Cv=Q5{J=skWLR49OP%G)RgbEVimeC^#wH$u(YC4O"
    "$DtYfYuOq?4HxeI?5<&VZ4kw~sDJ{U<?gEFpoEtgCy4?|Z`q<<Hl|_>gAuO#=u)dVe_gZs`K!hiBMU8<fRv7M_s5fc=am*(YCq5{ONkBQK__p%"
    "#wk-r7D!e8*U=+53Cr1i8SQyvvp#-#;3R3vhD5F(<Gku1n=QB-keA|>i)nlcLQp@2gK-Js#a|xnM4Z|8Y3?#<!-"
    "<qXldMwGyc|xLev0jGGP$?J1aksVF7Oh&|H#yujQ9#Vj2q-!gxO3<@(Gl<CHu5VT5xo#Bv}XN+-"
    "tFlm$v4p%jV5_{(iaUxt;7;2+^8ELIWaN85~lRRD5^@3)dxSr7q%{goIITx;K)d6u`n0MXuhIx8g^=7sXZnFX@McN3LnbL<HnGjAlrI^Ae@{(#"
    "XAaLRB1d5E@`-^A@;khAWw84<;d{U+@pde3TX5q=u|5{VOjRcV1~lyb7a4-W-"
    "NLyWs?#pcA=(veR_1%{pgvNE3u#rNV5jWw)pUp!dq{Vz)`u1k{x*}CZRyFRx)7y^8@*1X-"
    "3NKYzXJvNFS0tqlZHy;(5^(HLVb9i@Y45(7_>zw~Hr-"
    "*K9(ULJYl=>*!QB8c&?24{0e<p6EE$_iDlhU6@}bTCJvz8j1SC1@z68Z)B`=1@LrD!c~1}%5X^IfSzei`}~H!uUfAO`qbQnDerQ&-"
    "?bvWGy^CXD(Z1_-IQ-TLUZ-#Ol4-"
    "!^vJUl1YBaKI3bo!xw@i!|FvxNM8_%=U=q<`HvxswrbTAl1T*?l$|rLL=qv>vwv`go1`uU;IYWc&v{IzX`dTT1cwHRT{e(!^Fhv3m?@QikRJc+"
    "%G{L#yD(asoUcz7GA*DhoYoG3Y#{zWHw%bVR(awD8cZ3Zyqv*m<w0Up$$TQU@zxHliCdG$lcW5Gw)7tA9o1tmSM?*!p8HkZh4&e`kIn80Ik>zN"
    "=N9auYP;<Ve#(kR%_Gb~oz@#vxrJZQhUnebIrpnE5iH3X>z{+R`;=?SLdrs<RB>Egs$Y*yKzODoFYz0#2Gb4ir+PkcQcd!1a0;zMfAeuJ=7-"
    "Xa;maDCQljFw8?X0if*ZPs<IhKzg+aeYoBRlRlbGqfZiFy%qwq4jzX+|ti_UqP12l=1b8^Yp!ts_zBiAPV_@0$O;Py_AXO<{Uzjy28B(C%pDY4"
    "J({%A%SK*mR_asANL~K-9V)kvFUtG*PT1()+#xY1deyUu`4pb8GiIaLs4o@hzlvvmX|Y41QR(LPm5a5q_B3-"
    "FbZssXA*BanvEQ3=*M5t<i<|$WmO9rU1xkHC3hjj%xT(>@-d`wf~S%({;4e0rK0b7X^t7GzqLQBnPvdKb-"
    "q<%TAvj(k)e2vpmf(r2$&quB$9EA{Hr)+wnpv`lBD^Yeu!vuFNQ|ZtDK+f8<9~D{0P(Q>o*z1Fc179ePT)j>w26o=u}w*$P><jMv6D`-"
    "j&{wvk{b5xnP{=+Gj<=KgMc-"
    "2oM&+bDG7imdnn#_~aRO3Q20hxoOorKZ;NGXZ^PNbUl*XdvE+z|AliH=k7#det$X!g)09lLE3TARpF;WXrCup=w2V6K7KkT6ARcsgX(!pK3KNz"
    "fk+lE<lB7UN;#U_q(OMx-pSa>SXnBl?pvW+hy&C-"
    "z!4yh}7i^(&M?D0g`LoN^@Z%X$lmf?au1GZeoWbGXi<i$jiq@Pkbe%)$4}_C<cM0rZ`5@mf(+oUm`E*z^Rd*Vck?`=by*ZB64kx`MwKLK?`0l1"
    "=0NpRR+215=tl}>4&a9GCkFg)`e4ZaVrkUVQ78M6Kv{j>S4KP1COt(L1~TjGHjDc12PGzpV?E-MFW+Qu6rZGI1ZR1gG=}-"
    "*rLQ;S6@!(DEGDLqVrGKM}v93nS9bmaoo94(3~k_mze;mYVR~LnyRMMp?FT_lF+I%f+ATK)(|t!TM=tk7%d0-"
    "P33TWWt6^!@wEMo!kS7#Tk__oB`L_;8b3SzhHH>9(RGjHEpT~6CfCcH7a(X}adlHfBDg{xU1qdIW*TUK2C;8BgXppL0)ZaMX!)MO6pTR^=`+x+"
    "<4jUOG*R8yN^iqf_&%o7N>^v8&l*vE1NGijNpfjK>l-@X8m8szGQ6qpUnc?lB(}BdX|9RH?P^SU1=pJ+gXn?}UJet$MBpP-cUzDJcT$R$ODrvc"
    "2N<Wllc@>R;l@DX)c!u*>-ZM%eq|f<?lccb+v7|j4>KP{L+Jk3H!zwG-"
    "t40bI^$5x<~Sa7O@=bk{>v5jXs9m#0dwD9z3#a~{8MZ8EX`m&s=i~3Y(%oe70szu5YTdytBYfx9R{Pu<OG*)p38zqYu}N(0BWUOK^KgQ)&Z_)*"
    "4&(Ob~Ss%z3$Lt$yO(Y9(D%&D1}XV<*L>U#Pf0i3)Jl)^q*tQu(|oRYh`XquAJN#w;2g4=4fHqA09_N|GIkS0Pq|Gy`;Z~cuoztDe3qB{DW9H2"
    "`Cmbnh3EqeZ@o=JkZi;z<K(^!ISx`hMJ%1_)5TS9(t*)(M-"
    "u3Qd9*<cj3B+v;i1Z`H>>xD*(77Z7ceeGrzC_wQ_#4LpNr=3WhV9*SMnmow~Np%#d7TJ$wo3bLozpcU_npvRnEQ^=f=>-"
    "R|iZX~gZ%G+yfSBRDlV`nCJw%A-PAI4xVBIujx5S?Qy29BfQ^%J3egkeXAr7@%LzKXffc-"
    "(%HtEGYS2oke9El9=VZ5B<T=P{d=x{5JtaYl_+rUh%lze*|3)F`4Fpr5u)02o!u9?)MJjEWXmNjPfV*41b~V>y3j`qPh|jbPaKu5^dKva!NNej"
    "BzG8t$-mIh2B4pk#uoJc(#)9EWN*VnWT}NpN^Vuz(bRGHLd24;tI_qw-C{FGd)a&yt(`c7E9gcwjpy;|NaBUCToZ"
)
G_DATA = (
    "c-"
    "myW2bLq*u0uN&4dHk*|A{p>z>p%Vzgh2gR;Cnj3=If^<um4|e)g&5Gv{2Ro%4zRx%I={KDCZEC;zK_>bU&)j`gW)^j@caIy*mYrF`0Mt@OPYKV"
    "JOu8ufhUxxJs&M&ait{{PQd@qhX*ca}N^Kfd~ub;swnGwMD3w3YgNNUx*ZJ{OPI*7&sh8GG>cW1q6(`{OG==g!kt<pJZ5&lod4eVq1bbDUY*j="
    "!I6#H-"
    "Y{;(N{~{;jv&+ufIsXrHrYt7opyUHj8#jkj#K#^c2I#B#*{+Ir^3d#!TzjAiKYQ1{jqZx^2#|J3W9u@HrSspsAvUpH^l`o&7@#e>!Oh}PrDN{K"
    "fbqw$vgwl+?WNB+dB?HYf!;xor*mU4Gpr^mCj^%=dyD%D#GU)aYgv3IpJo~*7i<H<&k*R8+JilyX9dRei;iw}t%TW7`B#Jk5go*CaBi@`sB_Ux"
    "y%T4E_$d_^qYy!Wgc+dDozPQe|$#=hxyTZwaVXWz{m#Hm{G(x0_r6U&KL)X(|lwc~GoI}l4cWA$Qt+i5Hxzjt&1Tl_;T!MXK%<8N&7C!Uz|5L;"
    "6h=QVaY_IHn4?ijpBjgOhJT)bo))?GQ1wZ)N(?~VT($KYzW;~Cd3drV%bogQmh;{S=I=G4~Kd}e#RRNbEy4;h~qs}lPj8y0&MXKBP5@wH=bK77"
    "p5@6rOESpU6qgX*nu4&&^^wofk2TJ!S7HJ&}bs;@XRJo+d0cX3kn8NJUw#;Ak4s6{)a*R8`d;-AWlBN1yB4;7EdU&WT{@Jvol-"
    "?8uUq9wj^^%7gncEua5*3TUAWaIA7i7lUHRla}z?oIp}r#JQ?9`n5%UFVopdH-"
    "(gBFl4PEn8fXRpYp~74JJ{T>cv$K6FX*Fvf?(d(}8_`s3K9I2f^pE#97=$ESxG`0y6mmQQ?s?eS4F9*6&oC5<l%+rV?jx0D&LzI7nS@D-"
    "1Hz>SH2y>S9sVb}EracaWi#g&Zjiz{2=MA|eI4qTkuTLurf;{j$I`8e9~B5@q!(_0v!RXAGQwY|ec9$mrGw4)p#Rw(ZO+}_8|zt%mu3`Zs*&QC"
    "o2<v_>R#HRIrYb{>L%O#PGiO;^}#3xKFOdQk}XIgI%%NCa_Ryme;wRr2p#q7FWaqa8C+Qk1mN^C*wO)O{E&4>$r<AG(Fc36!Q=YP+pYqM%Bu0D"
    "uw=%4=4*VR&5S$yEYik#Y)7MGK&`&+^e_}TA}8IO-"
    "2b^3ewpPM&YaYkbw;#K0WW*x6nSp3OxRl~@B?<7B6{wa&U!v0Tef6+$Wc>LJ;TT73fXWQd~#C?k&++)kv;yldwrGeAA6(iPnE)_l@zCE5Dn-"
    "%LAzZv&4F74qRS_#`6N26^$Se<d1dR$-K!+7r!)}oH3rwoVj(Q&OD${we*G&VZSUzn6w1a5uY$kIpr&yD@oKg{@_7!u5PtbDBT-"
    "Q2WzjS&VR3>DTbPCd8mU^DoXySXBB>7BS1D@;<6KM9i`D_p|f*#m|}oLgoE_p-"
    "(v^3yzKJbMdonZ7cX>xMZmHflGVVX0xQu$~yVGJC^P$B|hlyk6~mD4uTbp6kh{)Xs8qRrvPssc~pHsTJ=Pixp3~Wt+nOUM|SOjKm=wSZfYVT;u"
    "Q}$Da{Lezf>(+2nZW(=W@%S#Fr*_`5imad+kWXMBO}ytX91B|e;!7w52r@eA9vdK{NnK-s3s``p-nU45=-"
    "+{(E8or@R09A+ohzZb<mv&p0BtG|~rejHme<Hz{Bux{am>`8H<5v~w6a6`l2#4@a*&}Z-"
    "XJ^b_zZx~lAE>pqZ7i=tFg2jqeAG&e;bor+|Rvhmz?_8>>s}`@^-"
    "c~p+CMy+2DjqakK)eutpi>klKX!mOh#$m@+ZqxL#S%ZixQKG%P1eQgv$AnzM;s}IJcsyWEqSySRy`b0kqN`&UdJYt|1VY|R&(*;Y=7Kxw#u;)z"
    "F~2qu{m+laZ$&HutX3VhnWB&OhZJ75%F{u8GDWOoGdBMInGOb<Fuz6cDcO%^jZ}TRxF`5FAhE*E}O99K=FaGujB31;&969V&vlKZjp;9e_Y%y3"
    "YG^u@%kxtcVe(-T*lb7!7b)O)D;2YE@|?^aYZCE96R<1(84#xp_F;$1LGIwt+EsmhDWf~a*5(4W?ZX-"
    "F^xMx6j3oH`o~T<5?<HQ!X`}ShRT9PTo>nsn-tp}%j)1JTs$5lPIuG4g!K>CzlL2x9PU2vQDlbAzOg+RNeqF);S&#Mqk)~9@uTD4jsLZ{eO=*F"
    "d~n#_TOEOJylU8nskmsC2%4`WNB$<f1~ytzbc8CA7c7Obk&g7(TJCpzWcYa!6m}5{5}{4R=|izdguU^8gs!~!h;T0=v>~hCW0N<pfT@lgV@J#!"
    "hJW#QJ!0IsZK2}JS&4>6WRv4uM&Q9tMwA{0G|ov})u#PE&wV^{Jl)4YpMsrvACBWs>-"
    "EoJ^9F4q(lAuvKjYlXf8OF#xZmDBHoLq(lO63oZ*i7e81dV57HU|lCJV2Pj8%02_|a!{EL9^ahy@LU6Tim3#Y*10lt4{wTnp>wL(3fxKOq~;FU"
    "DQIxRFzDex|&A9SUf|v$Ih8hoM+dM=z{J*T%<(H2&#q7KQ&EVRl$-"
    "MJB}Dyzj}sKjGeqh+_eXV&$h|3FH4p4#DFrtW3Cy$+gxCM+_SaDlZw%6lWCaA|8~agE(A~hQ95D<={YYD>1N`F&&rKmma<?_UqWS$9u`5#InYj"
    "o1`T2FIXd)-|=T-Bh$gghY|f_IO4}xpshc8R-"
    "muHzoHB{JUf1_61M4k;^^wfN>}1;*5w~>eGlg|!i2a?%b9!S|HQ$L4c&3+BM^@OgX9vIIYwL&?1n<O__%nPt1vMZ=kC7kNaG*k`C|#TqV&am-"
    "8X{1*b{;`Y_L+PZ(bRmHoSc#fLFoN7fIk|5@R@GU&?|eZgKj+cEXw^gP}){oc^O1`7Y@@NQ_`4OnxMq3NPco+ITHg1Up<E4)`x;z&v!ke|(rOZ"
    "$v2CH*G*%@}oGmC|h8i>p#1qJUQ=L{A1h(;TV&|faoutUPwh8bDfj$a=6b(5bSy|-a0?JT05-"
    "vObjEOoc9~VBYcJ;EZy^~pW{_X7mK24EaUJ=P^1z@QMo=pC-MAnsA8?c!$fkU4~h%m50X<SQEC41@PT5LH%CX7r*-F)tY$=Gd-"
    "*Cxyxg8+`8~M>W1xqTt!d66^y?7{Y8m;GFzk_rcO?@>a!713)<6qa3mnTHt6ACnu*PxIm&0#@@ft^m=pyovh(@-"
    ";vG}Np1Bp{W5<J<424J(51rrg+U-j<fXI8S~q7{paeNUJqWw{ZVb136h=~v?$z<I*^>-"
    "@F|jt2i=OG;STl&KcE)dQHrrHXK}Vyolddr_tm=fVkT(b<m#y|u2Gi?Fn_(XsHIumuCrA_84FG`=N*op>&?gUQW3c2e;jz-sY}y~%6Db3|mYgq"
    "-N4kGQInw{N-;EB0crxZQzW_z>lSi?letE>_1$O!$|~r?@G<v%muP5zm6fmk+IRwIexc1~TG1BS;rq#$B7?y>X6;-"
    "s7r{)0Rwf#o0%89EVai8P|5Xzgy|a;i8eiHo5fqH(qG~V__TOl`pq8Vyd_a8S}(eop38QT@kuObb6HY;PxUQ>MfE4{Ugz;L!ZB9Da=^>uXageV"
    "khEkMZR-zqmdy*aI`q*_+T8wjXX)17{Tm_h@@-"
    "*i5#gg6uV@y8Belf8TER_ri3dSp<9@mc%L|;EN7UGINEX42$*#)B36laxqQXs4K^{94M+IM&bKJ?3kS>2W*j|uuFEyxu*KgCq!9i^<Q3nje+a8"
    "uWxeh1h1BgsG%2ttb}6z|fjNY1pc|v;p!G&(GGvAc@ONx_ECU%Frh=$F4#L{@A2kv)2S2<(*d!1E$6t4i@9hCDi-"
    "6<!EJeZ{cdaW$jnBkHIr7F++_0A|9;FzRiZ5P%upLS5GAcSZ&|&PDp_DjdVG!b130PU#FbyB#h1jy{aI-"
    "~1+;H~FiDQ%3P|OukPyFxhWg`0k+Zdb(Zp4jPqhT6}C069XafKBSVIkwBt{EZ6;8)`*BTHS*_-"
    "mYhpctpi;7RqKb)B}@XlB6IBaZ|0=D)(6#J6?9#}%v&LvSKg!W4#moRyc&y#)^F!mYRo7lfEq68@sFmP7XPXe2j)=W$HQi#TR}22l6KPjHa2s<"
    "BUVBxXH9J!1`ZN(j74d}kOrg0LenKSHzu#K*l4FBiFtB8xa^k>>6We((<}Pr?_*i(OR=AHNcjcwPSb*kTgH<!XT-*ZG7egdHUe_EI1-"
    "PJ9H}K&(Gk>xcTs$&15lFg+Fx^Bbq0Sd({%C?+0EHlD&kJTu1HCJujcl~P8I`ym60Gga*%<NxfTyf#il7=p&#jh&6WEKW&L)r9CEY+V?X;b&Bu"
    "fH8Zo0Hu*%&1E>G16qpBDPhpABKJ{+7m+f=5hx0G!iBDPlqf&U--69Q*(*OLjUoezr3ph)^-"
    "7yVyFsIsP;y_3K(P3OJAQFEOU;&F<4)@=5>@B26BJKwF2Z!mAl1MNDd>`65;z*SimdG5EcsTDmOExmxG_F0Y*sS_28voKP81oY8Zk4~Bwt$qp$"
    "I&iQdZVJ%$|z}lS>wn!O&feD-<R>R(c4)H7@i(fZS~U@nBnYvha}HRe)sWgP3{#S`HKZIgVCFa<Q0G$QgErXAiF|kD;Q*v!~&0-"
    "UdlXRm4<W56na5YRec4FAKX|$(ca60RF>W6%hIkP%&{l7(jqt-mWO(18j)6Dh_DjKjQF*(@D!a<Iseu0ca9nV$gQ|0y+*Is7Z<2`%yj@-"
    "bGON>m4Zl#5c|J93t7da3cLfEY)vO!9$>S7<~hBq(KcxLqKet&Y@@SoV~6(VwjMnU`Ka268-pf4s6Aa#rsD*B4C(%N)k|Ak-LCZLeHz*IA<fmX"
    "+nb{Fn=@|dLA$m+(GVkRk8qrjQl>n5(5CV5Wz(sU<*9N3eOofz}P)SD5c7A2!1B&!&!;AXuBe|R9%TUbQ=F4#Q<!-0s$k+$hh-"
    "+GZn(eWsxn6ye{nf7OE5fZy^AcwT)vJt|!)`1Hf^}I2Z!4xNYIT)B4LN7hpHJDgEb(!+UgH!)injPt41&-"
    "U$EV#V=@mEZMHVi%o(^^{y#<WP4)4Rp&e4hvBZ|zF1k+f9k1!D!!u$JfQ%Jg{QbPjT~1nlnjoQxE2oPCKTaREh-QF`lwR;IrrGv$F9Y{4ZS2mL"
    "!2u7wDH1N%Xq2$55U(c<QU}P0Hq3LB%Wn8o)|H%95~R(@FZf%dhJcfON!IDsswFT<8Yl4Ys5JjoP<pw+tvyGxAYe0HS8>rFQ+78bqCTwKXDwg="
    "td-R<C`WBM;NNuI<hRq9v|wRahAIC4U+0bS`hEi<0*Po(hyHXS-B_<j^FDlz$)@#TOyLH^15UN6k%jMR9<AIH((Hf+lSisJX~t!3=x$3R8(E*R"
    "k9*fRmE)E5Oa76JlY`A3sZ=5I7A{#g=<V)S3Q0JjxT`QwCk6GS)3pn{mQ4s$Ku9RCy0QEOJ#Eusau#Pmp;LIxVS3J#`9M28)Zkb|JykuS#4N@h"
    "@BJ=5bg5qm>VYmY!R+SQBB2Y3jEi7;bR2z36#7AEMKSl!wN+Bca+9Ob`visbme{s5%)dLgX6kQ`63;pFjLhxcuvf%zO;hr%?N6>X~JQt!pH_x?"
    "BbdZ=m{*wK3Dds|A8EFv9X)WCHw})9A-d>Ov9=Xw>Fm=!YPA+sp_i`<%`OY9^)Qd-M@s?aaf8=WvUV2AF|rjow&#;UeYb&0TIk?(g4-"
    "1``a|drU<A7C&Or-?ud!ii#Wk_ho$=9paNW!^?qcb@K9_|qna35>C{`3Or8iVx++f}62l7q=7)-"
    ";=z?6bsN9oSk%%P9b`H41tI5YU*?DDJMWxk3ZakH8#=nI>KYJKnCd0UkOjgeocX0Tk#lpq9wdSh@QhMV<GJXwPM1-"
    "&ndqvzB$BhjXfYf2IT%Bz;P5C_@iwI{adt-"
    "|*G{lW%IHLz%8p5j@c7qD+5XeaiUn*ApF_Z;(cJs?|GQ(*u_TFrRS7`>n7XKw+8!+Jjdb<evr^Zr8Y@Aj=0RdZ2*cpZ*<KS@?AgzLeiv6G*I?Y"
    "oEFAR0%IDA_NG+{LZ_u<UTFM)}4i(t_KVk0j-"
    "PR{^~@MR|0P|S^od9ajN=qBQWkj^Li#9GE{g6p{CK|&r!!Kq<f;`n^U2z)O_dU_KtIic(otb`q3bX|?O`0%Fs76+skN)Xi;`>V`URS1hbV*(>("
    "`71Ix75wEC3AzqBEdBtHRAG^jm3ZGv?lgPk=|Ck}5sr_HcQ3jns-;4d@dL-Ahh>0e;)HX>3K39N0-3l9gdPfy<UKbKsW&YSQ&WbbRFW7n-"
    "k{nGp2!c6ElLfWTO8w2rY4bT&86u^)}QtMNPspg?<yZP#IaPjil-2OTKO5~Yg}NSDPx9d8`QzS-ZD<OtvBd<JS<08@WvswD<f0Dh!4fnQm~aQf"
    "F@$nrcj~-"
    "73aB<jh>ZO_;z?_30h1zNd%uxh{6%Hk#)4NGZcKW{v9AVGI4`kvX*hu<I+_h3icX?k&G%ieu+T2s7TdBOC#1>^7v4yrUM8vLTVM^_P63|!c<DO"
    "!>b%t1$;~n)j%kj$R!039u~)q?b%!REi#%*aH0gL!M;*eS>`T&yOm}$R#jZRK46qt2ntjR3r9yDH6k1+E)Z@CO~;&+KPBP#6;&PMII0o{j53L3"
    "RN-EKYRNDu;)oD=5c*zXa_k)3h4ITZcoYE5qEDRhcJcR{yA&bE2iDnm?!hF}2dq`0x<nFHno3ZyXkm!C>NXw~>~)hF%791YAC}VW71#w^bPN8f"
    ">e4u2jIWNf9MQuvF-"
    "l>R%CH+ALAj=<DaIQQbp#9jMKW1_I5i2n#<GRiGF+ol6FFl~%x4V3rUq=UJtqd9Y5U@pw+KYWN{7z0D(m=`u+l`pR7&DE;~{TW*OwE7dF9E8>t"
    "nYG^Bv+4<A+sJFj}cF#TUf03LeGvOe}K}hDfQg>c*<55Y{X?N1z+O)lM3-EUOOaNbP|rbTqgP9PI-ZD1)(pGZm?9IXYZy{=wAgS&l&?#MmZC!Y"
    "hfJa!7`jt!ez<2-*3-"
    "(d7sUQH4}vtYq^AvBA}$Jnb?*F(qNPE6orux!<?BZW;y|_G(u|k9Po4(vc3Mw8W*%I(j6z<k}})jKbya5V@)V8~ZqwkFw>3*HGXv0l}#*MU-"
    "!%3n}G=9&{9oL8HVi=gkG3hfbCz?qXt`mox>Jn+VG}I5&bKoR^r2RvhoFe#cqIa2$L4PBpWNlL*s60fQo$_5%4MnGI_fS7JJ74?}k!w$7%K(Nq"
    ">U7xKr>976byh)-"
    "<W4;s(|134ZiJ`e6jDjr`x@q+rbcs+PPT6Qfckx(0gV~Fyb5+?hkI0WGnc?QZilzddaT;fkc;UkK?P!Pjfn}s7<7v#~kY`Y1&x{Qhb14p(D-"
    "gWTCelp@;P3VpSZU|<VEY!hAoSX`=b8@Pn(u94CqoSNqe5Kga3|d4$EfisW=s1Iyd_fGx{le2GAoF0E>T!C#9Ad-"
    "d`PFuH*_2>!s(lg43ML6prdltR1C!u}*@F{f4k1l;1;g_P1MKEKkd2d8hw)dQIhT1pacWza1JY$5%BQDGi-eYjLzm#>Fh6&RPW^t|zM3uMA0iT"
    "kC{Z}X29C8;^ip(vlmA2!*Hx9+vAC)L#an@amg_*zDq3WD;X}eJh?4+8NK_GO!RLrM)mCXQXQZF&I?Lv~Xj`gsHd1IX3c_Iu!pXS~Yf(@04UH6"
    "0P`@iKaWP%=sAB1LVoen<grCPtf?j5@yr3n<*>z&GSgzY;-"
    "&K@|lNau_8G;E160t=oq9||G$uLIF0UB61H9u9bn^Ej=dJa@NZaD6baEYm8t6*Z})Kw(FXFR@&Rfkj}v!kb;kkjXupIjsn5hFGM!=fl2ythEtE"
    "(p2+niZcuYPn72Dzf-2xf51E;|`Mt7P0V$4P-"
    "*kD~Ogy3`b)Z9?Lmhsp1sH#pw`9^x6Z`fx;irUnt+!<xmbFBFwJx;Y%Hza8+p|jN!1Saa36lF<77gcSS0ZrpC1(z2WcTJ`y3omNH{Eu54J~ntZ"
    "KT{$0Q9?L!j0WSTpNTlw2`<^@l4^=q_6|9_a#ZTePmrM(Izexv=Wo6YznLa#V*$*JN}h3i&&sf4ltk&kL)Mu{@q31RTL`fm!n%Z!dVUlF|Y<?x"
    "w$ZL4yiGUo%=p+&Isj*PfwmApXkPz-"
    "A>a=gk>G(A*uguTsaQpq#SKrSW)E$R`brVB{}r5$2PVR&P;){}9?)#CzZV?liQ#4*DtVX@;@b#b)p=?c-"
    "6Q)pTt;0NmL^W>B?Xmc2b#W_8R;B<-"
    "&u<s1sy)4n%I%zOJB4jzn_qf9Gzt&A#9Hz%*=Qqs(XJIbz`uk(KtA@EHP%uyMRJECO;}HColg(~gTi7JxiFbrdLDq#EivA$ns)X`m#ZlCWVKi_"
    "+CZ>$Lz(wm$DXzA13F1~QZYfilaHjNxgOVD#T;fL5*JD>Q;=0r@ywH%MNW+^`JGkt-"
    "^aMiV5Qf=`j~#xhDm!TGrHh{!XLc#x#Kgx_;YE19CNgDY9Q2teS!#rUiaEsCiolNUkm{C_$QZ>uBWH%^Ogtd6;q9{7pj2Abu6U!1m|;^zXxgSv"
    "G{ooCcxvO$6zw6w?_>zXWet<0>H^VCqzsK@GeO@-(#V&Oi>Sx^MG?}vDhb-Q+rH-lm}pn`6-"
    ">E;W4{s^2Q3$3ur#H|7urG6WkCg+xaP`8rfnPVa)D0quf?l9AZLY1bBQNzKM~w8<&OZHQi(!U`S1w3?iKQan~9)1;+D*Iv{Qt+ZbF#~F;3psZ_"
    "NT8Y((>6Mlii~vk@bX(J~=)7VsK5CeHja99@!%TK9emfh3cqx@e<wj6WnR?dmGHE9{d=8l7MtPK$zlifD0qBF7S=2dGk2g=^yhJ|C;r#j=R&Mj"
    "<7Ru3`Tv#)n#9h6+H$a0Rq+jocps(2qW<LgrHzCE9s-5Gd+R^f`9xkZ*{PMc6LyCPoa^+#N1hh$}Y!0uG4pV7_$tlZa2v-H)}>RZ-suFc$4x-"
    "R&<k>1Rc(+gN#0q>I5^laL@*Z&T$`unx`Wnlnp42l8~p4sD9v!r`>cPbn0~f!#wf3|BUG3ACOBMICPk!z~azew9|V`#Zlw=NB$w_yihbK*U?8f"
    "L?*Yi(8?VT(fX&mWLz&2E}v}Mo}1Y1f1Y3A)A|ypqQ;G8&b1G{LL|tH3|FZf>DD6TOURekj6y=`itVsPj!O9+>L)S>nQd!Y*o15nOsD{%hV!^n"
    "CL_tST6yIP4xCl>!3P2STOYzZ23RcD=5guRkuOKl5P4GnqOv9Z2l51AlWWe9(Z6<oUO`o_%k98NI0r2UlN^J)M8>%%!Jsd{Zr{m>t{~#ugZUgS"
    "ryZIv^!ef^M_&lyfrMq_&uDU0yY9VN?XbCl%>P1<~@SI3iZdBn#$^N7>hkC?N}8`#Av-Hrw4Gi2$2l4Jm`7YRHT)VP7)aUiiB5?6g9k{x0xfd0"
    "BO}#S;YfTKg;zUoy0e3tHbz&DW+Gn>EFWsQ!#X=5s~XPfnt>xNuP_fykA16;7cm`E-Dn`4wc5n=Llb=uq6~w{<-"
    "|zu_96s8u?ntEc9)Ny2Bl+luO*p^`&19Aw#YdsFe{A#gMS}HjIY1!;C5JfjTt#FOpkdFSVEa2pmIKJzv=!f<o^WP|S5th*L-"
    "E=DZ|*65F3+xXP}%Qk-"
    "$Wl<FT{byD@KtzzTx0qWk6z!f1xFcqs&#QMRjZd!H{2<F7bMH8zl_6E?Q_N0+faHOs(bdPdOJl_GBRW2>WttUPmr(lXK?qUtp_ppPB<;DYqp;A"
    "OiDiJ%}R}zUM!XR)oyc}Ot+=K~+9C1OBDQHkP52npNh<F)9_8NL{7jkz@EFLFigQBE;bEBSe8=SXTqo?SyBgll(<{p?@)&JDpYTGH|8dP`mHFV"
    "GnqQqw>NGiG)j8o^85D`vM`itF&T$iLS(Zz?2Q(e8PF88SMj&4J)m7-"
    "4(_qLyrK8btMp*A{I4G$~ijV;c84%o0^@SAIKK(M2me?l+vQEs8;hWMT<%uqlP7A~P$>Js6?vSM2)>pqJ}*E2z4br&v&6Ew#`ScIPE9`%38SWs"
    "?r{dNPV*EM(MQsKH?(pOvr2CZO=H;i!Ag_>CQaEYYt=G%9GqWSdob#*XMSo(;}3_PkHR>~!j`?{(e*JMzrZabS);&>l<I3vFC^rsj1@@T)y9&R"
    ";-UaD5M@;_`iHl$JHGu{**!R6HXiv$b2ql5S=Q&l6a0>Sh{q^+4_il`VN_%I*)!-"
    "I$bY|>JpB2()_l>(`suF(L{(FCg!C#Du|as<Ooq?1m>8DVx7IdG^=v}pYsiB~ZkTltW<l$oSo(#+$Wl`00iJWUI$bb5u?8)nsXQQ3>3ia4TiBl"
    "JQ<B5IZ%Y73?p5@4^IP#A_Wj(i^2F!#j8!WAokQ=Ds>R`oIb^XNT+O0Eyk#}d1fECR5-n;J&9F8!6um@bV`q^_da{E*8^+7AwRP15*N6M-"
    "=u``$%9sVdSm<p-`2;h5YEp@uG+l?=%pmHU;@!l`KA*zDKX!09GSso!oofZ$Bj4$aJ_c&n$an3-"
    "x}0q$(ksQ_~yDLD|!1k<j$QvwejM$3j=hqB+~S$2_Wwi!g?<b^xv-BoZ%@P*>B>nl}#y=}T{e^UK5d3%U;ag(kmh>&ftb3oaFt|YNaKBA<6uT5"
    "R?I9`#?(gT<oE37b>L2NG~3#0~hXY(=;uPA^5)+108yG>*o+FqAQ(ihmOz+NquDnN+fsTg%38oD|V+afQV4$;E!OiFKxr;D1+r~}zr!#q`UwBz"
    "Ew-A)W3{%t`ip9C9reG6rX?arEt0aHHmtu$(jnoJAegAAx8Qc+Pe-vi>C2@Tk*Fb3C^Y;q?-DEh}ZgwUhxvPmCCb$y4{-MD(g9f&yI3xb-"
    "~K6bWXtNdRyZBv;{D1)Yj>rTE)NwZ`dH1xAJPiDuxU<Z;T2sv{}xuR+<x0nd#QWLD7gyZSp!#ulIF=2xx22F|HM8N7wd}p&93dG)C7hL80E42&"
    "ncAVUJf((pe_r_HD)s-0#9R=`;Ehw$T?eX~qBY-z<@-_7CU0k#wUMG_^()l4Vh?l{lMV>(rqPVvxOO8GHa>*gO<h@cr&8LW0L3Ne-"
    "?3Urc2Nx_+)@1MsFmyPe<Ta7*w!Gf*N5f@S&Xt@=q8PDNdpvp{B3R9`vQ$7_N%e7&D4?J}4Wb}xkjZrjKao@S?9z?bq*j(}C|nHOi_y(70+XZO"
    "o3$ufH+P1@^ncWZLO^L<e%|7MHt3bjE}NJtE_R&ZWb292T}0;*@P+nB1|saE8Li_3m>ti=$CC-"
    "iodlloF(sy~<I#Tr^lfI|b7O_Ei%r}k?~boM8OZ`&5=K&S7HtOdNL2*dY5j>Xz)Z}lRgTDS!BrR=@FfhkplrHdBR@AfEh-TW0$IVBe7GAt9B4*"
    "l=9-zR>|$;uK>#MpSa~GliC9i05<^*hlIS9W-~9b@r=2=Bs#wZP*RzW^{CV-"
    "+`{xojnP$O_#@W>bxgtYBjl_45aGx$)S|8Ok;Py&d<>`1JLoq#>zCY9Yg-T)7tH~3Ko8;<Sd6_<msI-"
    "&eAjV9!D&NL9x)n0lG7AJlU~VC#xCn=*&<_0<-8^p8qP+`dY!|e*-"
    "z4Q1e8LGT_xYPinn(};dC>=v{w=d`Il^%cceTHvs5t5Rb`}672B+fea|4wug+y+ZA<vq2@nlz&NKK5P;0ghwXTcg2tYqi11TqRoBE@NzNr(2oy"
    "+aE-"
    "2@497${nm?#<Xc)xFVcbkoddT9Dw5?>>xW3zRQFtv~tk6vGMKjLMbljtUz`bL3;xejV;!vQvbWu3Ia`<Vv(!esy)T7xqytI4Lsy_9ki)Mz09YP"
    "=u*2g6g~uCx9WBzl58koTZs#yN!$~NKN1qUw8U(MN}GyPY5im>hu)EsEP-"
    "Z%1$c7tSEsnM^fSet^qK@h$RXIvVmfa_AEv8yRe5q9X>h6>FNi9FQ(w|qGdn4>QR1<#hXyr96J{^N6kO^#BsF601hF5sm?S&=ilR(@vA{UG4>6"
    "VyWx@J(spl7PFKQytc`emIG#0_71a>0!fEHvJ4$w7{n`!ng=qT~~BO(${I|M*bA&&))NcmcY2Lk}irw9ym{fJb1-"
    "rUx^%df^^?I~;XxOTqw=dDL04WYP+PHpJW$#jhSOFxvF7dvO4B=Dg}QD4TLCUt|po-"
    "}L1U1=ZWQtQs1D&ef_I&1{uE<kijCGlrsa7(_T5sq#6Bl28epLskGXo_3^C`y3MvJNM;4n{bj$Zb@&??ibG;;`C9msxP<B(S6g-"
    ")dh!U(J%l4!U1v?ZLGH6?FFtCIIZfVOxhPzaK>evAl{p>EVz?v|tr5k?c0iFwP7x>=c8`Zh1j9ucAbMVJoS*G{|y_qn6HawZsp-"
    "o5;ne1^hFhJPh^4s1O@wySsXZQR&!1^AtNQ%Wz;-7P-sgtki0I^+z;8WRv>IQ798GqD!WtL$CwFfB2hprOo}6I7ppHtwoH7wf5@BA-Rj7jRUR{"
    "5#>ntWvLQ{%!-"
    "(@YDtI_@QAaig*cr0v9lI8+lEg&O+zGmA?F&&2`!J)%&YL+{GJ1U8Y~(JVl$3e6LR3cC+v~h1;<otv~++7i^<R$Pm^SIKd~tFKK17a@#ctZ)xU"
    "SwA8j*Ih>zS!hYA=ym+owh#38QNaoq<B$u?CG^mUbQ>!M(%a2$2y_E*$Hl08SaCEf3)|G@>CraZk|Db&`uir`0zFCv?wFIS~oEEiwA`qQ%?e-"
    "`hfmfDV^!)qUb{r&xs;(Cpgi9%wGa`};27V#cvG_^az?1gVr3<H5PZrQTPmvElAX+SSBGo-EkYZRbUQx10`v?(_A>d?G5VO}>GTM?R(HM=YZX9"
    "BiXH-O8ER6}kqkx@R%9-W9Eiyk}Mn<PD9xNsB!SSpFp)S)b+TJH{3l;W5!zN?yVP}TlCVYS+@$6m&^w~=}9p+L}1w(Na1(||-"
    "uia%8epfyf8CSd>2gnr&J*;|-Rf<t|(`%tLEtLQ}GX2h}VMjKx-l({;OqR$e@HGvI}G#MJHOn088LKYHLf;V-"
    "c=sGCUMFcNAG#4qJ<{imP^4`H3jICC_rkEje)oXD;Wp*jEcgb3eODEPqgQ-"
    "Z(*z6y{idrD@23ioXc;d$6ZJ{C<;r3L8fNOzV;c#yO&IiNgLQenb2~BsQ9CghLp8oc9MmAG#vX$nK*fIHe?0zP2pgs_=65@%ShgxCrDPmu<g}U"
    "f$Fu%>OtP$K@70}<^9C2k2F`Lc-iRUV24l1+;!!*eM4v}BVj}+zNo7bafMze2sQ$u-"
    "6h$!NY7z#d}V;gFp+W}xzMN9Q=<oaNkG`|}STkDDNV*TRxXGQ?L<D;zb>wvrAjUq7;TUJF?8bkVVj2z#H^--"
    "L1b?EEL${z_7X{kOC@(gjxNoIJg;(+b>mD-"
    "F8Hy^b`l^|z(6aZe*PZSB8Qdu;4;!FzLtdc0D3MNm#um@qA?G5&LRiH$rqi$sKjd?03*_w5zA0u|2#o_O`%^AqUua9idEtFkh*2VQH1S)@}vN~"
    "KT%%qL}dD1&pnNkUD{!@MQB<QE~gh9gH#QGOy*Hzei1uReaHkLmk%4B23)k5im>LcLRpH}7A=&Ag#NRa_ZL2h5`w-iUCLi&IzTBJwc^>l-"
    "N@l0ERD-"
    ">0AHcq7+C|n)q`1~8_NLDP|PQJG&7NjsRzNeL>5SZvd%GbOPN)_sVt?oyipi4r3>2jlXHB;UL^h9klq#O}h?JR3UmpP^c4Kt{gq9vq03dp%2gE"
    "+b!uu=D|Rg<Dl`>CCQUaN$`tD|o-"
    "6q~9YjFt(<J@v<gjBx2JC0bLcN92JBvKbAec#ODC>Uwpl3DL=}aIpwRT=2%+$&Ne|I($uX4{<4*ySKC;8(%=FimaVTOSjKjUMG8y2t%kX7}+=!"
    "d9!Q-"
    "GE;=Y_4+EC4tZiE<M`OEDrUs^DJ1afJ;u36x2u>%KdW0W#e(aiCM#tIp9eio!tFvBbY|5G*U*J0KJ;W$ud~euydsW(IDD9qC7}xtW4bq|IPyy0"
    "kj_=SLswu0pi@zZr-"
    "v=9x2KDr4mmXrfHx_d6mA4G)RPyjx2XuYTI9IbmjaQf3X##5ovw$dal7Y=B|T)XrtYJ1G0@c2DOg;rBi`HtDmfz?x_og7ZmLMdO5xRq#H}!R*d"
    "pRywI9RQ$?`>G19*C*J&CInNJ)JMNe=27in*YV;pwwUozAlAmewU{KfIzk7{iQ`7D=>0R8R~?H`R;&B}uy&0^kD1rB9L4$P)0Lx~GdmhxJq{(p"
    "$|9SN&BhAy*}JS?=8q8*uJ)lC|H+JG}|9@L-"
    "2x17JKNi~@f6C?<k<s7IQDe2onN|I$m0;m36GgN+lHv`U0oWP+%&$dt^VSCuXu9ZSQK8+2Vz62&haaSL5mQHhQ>RyHn~*|@WWjp&Kcjsv+_kW)"
    "qHPkl3f{z;p-$-A`w_SREvlj>b1qY?gM&ASLs+(Ax{C05aK9eqY|a?GVgG>p!}mihs-CfuibF2dcag1D^n5nEJ^4gv?p7F^x(uHq^EbuFoI6xM"
    "ZS>~avmszPR6-lJA#c#qP})Vk-"
    "D74WRK4K5sJtX=8;#Kn=$hq}ERNqJ3?GE%1nu%(ng3ym!i>4;Y%p2A)d7Pl>A`J^0cc<=6JEz+i~++U9jI4TCV{y}(#4l9sTr~T-"
    "rz#q#F*mTtE4H;F`AbfSX*8hYcRgq{F2|3I+aP#$fy?@m}Bkm*&-N`5X2JIv#)fY=<;Rz-_V#<iT@nB>){-ZXhiqOQeVh^pA7gRu;F-"
    "f&9Dl%pqcEVM}PF+xj7g+Of#_f+++?E3%;X0XUDnGSSgSVA1cc)NM1imDZsaixD0!L529ur4zpgx@%rGhlGpD81&XrvZoISNk2lw2|l%2AU05e"
    "t1JjwLEJN4dI0t4M)G<Av22v$Nw9K7g??U~)XDOR8I|OBn8q{BZeP-"
    "2k8GDC*u;TH@j)6ah07m&vTvX9Q%^MWpmLT#_So3v%eXmQSAX(sXM6C4LO5u7HNB_;RVrEtfm#4UmPQH!eQTHXH<ta+B&S{7o2+hKQw+&<pcGz"
    "Aj!I7~`mf4p>#XS)bq=6nSlKB*C?;yYYgM7Pa2|%Jo*Z19+~g&MRwrk<+}(B37i#=3}id{}Le^=10ftNZMWULgK8(zYV8^G7gtjwHheB+oOCdz"
    "Ew$amP@CUdtE@-gh<dyx8)wCci1F>PnBy5DN)CP<mI99K9V+I65)Z>FY)(He<H|4cvpI0vQfY}j7V6P4X;u%St<R1h~Ryghx4JHs<o9{D)|WY-"
    "Vkyw0|CFa;%_c8vDZZTPWgo*ghRc^j+5y?_l3Bc$sIT#h{rUU1-9Y1q@rIon&rJ<LjikT$Gtm}S4G(hq!AZvR%w`YP?3gMvP()T#7oDJLF_-wp"
    "q9a2rSiDNq^s){=|FQQQ?sr}rRk3bh2wA$E-"
    "Ssb?syl<oKl@Hv$s?^t8V(C5Hz@osTRNPbjlvP|2?^MwLuDZdyzV9p&<^lZJ!omjN!R%ZV`L*6*IWzr^?6@$OwLx$^w#Sqa(H_v7Ao8y{$9bky"
    "@w4$I1{LaJkG!dYkgoHHq{czN?LaiicZ^6~2Pn8!+moUPqpR2i^qC;wTlR!N9EWq`H?1{0NO{(4==1)TVSGp$jSvM)8S6z4?fBzEZ+hpSP^62w"
    "-T2Slv}Inh0lNY3^5Ny*?kUpDE@2)_(!f_|tj@V-"
    "j#fAn!xI6nz8o!Bn>D&L4Cxgjnj2L@JWL7A1g1ZY=wYSX?}f4NiMAJ+TIr&UzQ{p)Nme<szT61>n#fgug6?2ViDUNJ$1Anp<DsuIi*IH<KO>8J"
    "<*3)vX3as3mVB@_Gh2tkfK!Oo9HS09_Ki&KXYqfQS;Wh47kH{>H<rkfi!kP>3(1Ef#0DtY(K^L8@XQmC;h{Bkp&DP2L?xLjX!*=$plaNG+<MJ1"
    "G~GA!bXRoDJ#sio32Df$UDaD5e8Y=RY%*4}YCMXosN2<aAilQ1zse?{YD0Dg3%qhO>9qWz~Cx62x{A@M|pH5egJiEk&&Al`PL>3pGOBW)^{lwT"
    "K!clbtcWw^yysXt<jcfzb184@DTU8XEP~bSg190#~Onbm^C53%w*=kT#*$)zQRD+TN0OwigT-L3zY1idP6n1*C94j|^`ABUUt-"
    "0#lliPmzQ6wCGNCLn3c(hD#g^#;yo;#GONb^JJL_C85P7zwRSF?B#MSDik-1w%>r26q0v+L?VB+zVPQK3-"
    "hl|R4Tl8Y&9TPkxHBR?&oRfLY!UaG8`dE=T~AaTraSFvK;B|YIV81@>VH{yhMU73DK(3g6iqD+}t2eSr%ZB5@3X8)BIwj5_3d~qSDxbBP~xZ=$"
    "D_x`+%96oXDcYMXmLVig5{M4p!mEzDRruwTsM!VWUsQ-"
    "l<4KspS|P_!>2U%~(H6a)5{5q`LU@3OCsQ(_}|ecESi#An|scfF0v$v+H6ay8}=P8K*k0d#kwfWt%25wW|RA5a(D4<>d#-"
    "+EC{dj%Bsj_7Ga$rSHZ_l9SD;WU9;zvIZKM+Hzgl-4f?y%XSmvS%fJ)Q-?`&EPEs&l1zv3>)Ht7y8Cwd<jwO*-"
    "q_ho`cbodUV&&VREEBP<f5bJaYX4(O*$rURqD2$Uxgw7iML8@;a0#7d#b|%b3G&-q(_e;RN>(d+rO!an0PW-tP*PN%es!}@Gng_(tIX>TBF|5F"
    "gstAm5C|W(&2qb4EA2BzfyIk9DY>y(OKV5cb~?@sDDX3dc`vk+|E;LgT>+wR0(7}1FXItSYlY;o`Z;i=zYB@7XL>K6IPshN6lwGGoe!GLEu0A("
    "Rb_GQS;Fw_}aA1I0{v5I$~$VjDYDdDali2it*5h*4lOK0!54+(Xb^0dc!pAs;16j2){!Q>D@SjG+WkJkO&2QYQx2<y;4S^q04gC%VWtVn=wVlv"
    "dFlif<YN<t2)CeF-@08TzD~sTb7`>U0i2$_C9#ELp4NKZ=xV%pW5l%8i3|nS)_ZWMI8Y@nPy@dH425q8s^#((2IZIHeUfrE$Kv--HMyE-"
    "18}oh*(bbA6zL9!I&Ou*(Up_E+<%kPa}5JdaZ)fRZr=9%br}FX%eJku>&O7=X7C?PWpr5t%{7oilKIDXpabS4IcjT8d3h<En8s#Z-"
    "=?k5>kx#;CkZGx{^vhO)?)JOJR3+o%autfiqiGEINX~0^X~u(iJAe04dZigq2kL8It!It#?llpleW*)g(bnk#`@LYj;-"
    "En)&8nUi8bT;H!=wx@%Jit;U(A&&^ufw7-"
    "<}NN(slx)?e~Ze3J?$89;DdlO%50JC^TMAd+huNY^^`7Y`n{#7OTG3;oNfQ>lsPW(iDL$GehX&708pw6|L3;Lspz%6AUw99qDdI&lRZ?j?<6I_"
    ";>^I;{xbAGhxAOI<N;lI~VH;^WveH1sCg)Zc$3FKE@kt$%yb&_y?p@XiXNxyCk<PQ;JSEHh2V02B6TN>IGjolueFhzqnbd+|S33_|!MWfjk4FS"
    "^l*&pDf4clrd6Gaqx#X1>Eu4dMi1fNpBwWth+ZNWuSG{EdE2$#e{Qa%cI-"
    "~S4k(650+<9TW%6YRSmRf(@u(Ty=o`^%bqdo}Tc=n1o##FxE0vZcqI6p;|+81es(Oq_rY5!(%ch+-"
    "}9^kC@J8&ccM{$29~N)=}f>6YgNRw;|O?0>4iO7^JYN35I<0R*~K{C*Ehn8HI&F==DI6u90qRM7XMQ&@G-8CwjiXl7#_$jx-AQIxVl_R!6Lf~c"
    "DcQvEezXrkZ^c&%U4?oQ=o+E0}4k(^DX8v)*y`jUb_G!M&5X~^A0O#G2uJZQFLf+aO1@%hca9zf@b(=a4s6PX{Yu`>Y-"
    "S#(K9^*_Uv5|)sj?X@%rKW>sNp^T~Xm&Zb^!-lx9Nr&XLh^|gIVgSwc^_6jaMH%8b#V<+4zgee?erP9^TcGT4Ke*tdFr&%=-"
    "Xkx65EH61;f<>Gsffy$vCyrI!rxs{Lo8lLonYxW4mc?6abmDImF{6;6puiAr;a;X*Vw8=mR^{ZfdAq9t|r$BC~js1vQymKZI;CYn-Oqm3_=PqP"
    "Ki2X@BUFwnVO)pcf~^^P2K%MLVw6F;N-"
    "5$CG}QnFFMl_n@=qQl)SUISYr0s+$?bu0+59kI+k!DSpk7u&KTq01&BKVjayEajE2SF@n9B+<iBOlEXRnxDouG+z#uqnI6Fg}FT96}IWs|8&#>"
    "sHZV?tArVD7G`Y-o<56>Yfkd|tB3r)}h=8h~6I+9o%@?`M=LcjDoh7-jolg^X+S5$;vss-q8!)mKjiyUY%%ryNJ5&-"
    "}cxg9h(Fsvkr%_RD6SpoheFRo8_D5u%MlOk4i;S}?i87VdPBUXz9jXHO;Ihb<TGp>|?{IsGzZ&`zLC7P=70ZK9+YW;UE6{S38i@LG1N^_h3s*{"
    "9o=0tIyGom0Sxhj=OLZC5cW4ke2#MpMSJDLzye)O~6QwukKAvW91O}Iw_K*92qF`oOnHQeVI0>1B9ti5tuG<W)zWRlo3qFGJ3U>HznNv8JvFH0"
    "rRrbM|s%<_YdG!35?jERdSF8UIU={+ruwTuX{4%2%p9(AX!>L1GLMO7T!Ka#4my4QX%xP?+pR%C!6x!m2Pyo+zMhQW~j8r<#cw1Ysh8^>*bLdQ"
    "3FzM;f0!l0>X<$fd!?$Mk`ZRPkU``p+oDc$MS0DG+$*Rc-%7cw|V_1RO(v6|U^MtY9Dn#FCjG&y4aQpk}eM{+4a=^F@X3+e9~f(g{-"
    ");qOioYk^%6a_iUBvf(;9nl<?II(}-ItVXv)_QZU)=S`&TWTSc*8WO9Do2M_T09t0rM$SwRNso4`>KOUvJwWt36ffBwUM<I$Q6-"
    "%SVxOZhxPd>=TNB}pw-!My%{@XQGg{!RdP}Wc^FW4PJkQ?+xey~bazPIQt9WTr$YRKLcaUKL0UauRrwd4q@$Y@Ngrj-ev^_{mhrPsS2anAoy@1"
    "3>iptkh@&02CCQSs0vzXI;`E|TV7u5UVbm0GsS>TV&e;87Y~v66jx#q>`G%rV|F&o`k0g$>8L$ve0ABnA<U#;i);nicB1cU%vY&cqdyn4yqiOk"
    "%;-_);<e9&;IXhUXl>Av60FPSjnhD_Zr5jTe_anQ!=^c$PH}A>g|E7zSzxfAPTMm*bReZFD+euL_9^-"
    "v<G+Z%TT80`DyZjk!O+oo7(2mm{DG>dDmV{6E#?-QYryzX$O&yNE#bR+x;cT~)T3d7-n<($DM8(Zm;K-"
    "v^YA!YAh)SDM%{>ZoL42Dyfw3Ii!QlxE^A(dcO_jRa3eZI0FiJA&e#O>*^iiNbdqA)BP1#00;M8Pt1U9<oczM#;$JoVJnF{i_hZFvdP*Y#`<Pf"
    "rFl;N^?H@1@s_%nAAiY|Qy_T80;yN*XefTTVis(Nw*jm7t=Ge{D1rW~F++iEIFlLJ__6(|UwJqRtG7SP#Na?l#c#?G?`XSpyWE9YXv!sw-"
    "1>WGKE8KbEGiqYxfb10h>tLh{uLVmHoJs^?9Svt-!BvC@kjD-^&m(u-;-"
    "0zdUlE|l(^{By;ANb^<ZQ0?@FUyiMLMA7VNMmu+z@M^^baOp*uKH5g>}p^Uu9Ed1>bL7YTGfNg^sIgu0&L|G?U>#Wjs9{2`a(PO2vUJ9O9g)9?"
    "D6oQ#SC@L@i;yEp;?A`PLh8ZE?doLre*E^w45gWbFTSvl!t^dlQ>g}Rf;av#jst=dny@?;7vm^lDEP516O2#JJ8<{g>OL8be^D@5qJ5Q#5tO&B"
    "cqPXJ2LU#@3|^C>tT^<Gf9424{9sSk$ZaX$qI)w2s$Hh@pw6f9pG?I=b7q$xY-"
    "F?CCO?F47ZYI9p$jxQ)qPAIVNG(lif?C6_A^++3fF5H1>W#<61SVgg?rO7!c^|NOp&$o#?^67gDEVyG9BP-@|LEG<pdw9cMw!f&=T8M#-"
    "w}X*mcY+>2_@HGzj3W=pkcPW1Af)OFi9QIE6&5VOX;RE^Z7RgyPPMKh~(FaMfMaiJ^BbD<htEXDjAh4iKu4_%h~DB6C#vm%%^L>soAKaySZWC8"
    "c(+~jVD-CR{xGG?9{n##2Q>nB1sUXDl^pZi=f)XcG5*}d=zgO@1`)5Qrj{fVrojFaZy?wZl;@StG~dZ^ILXCa!?l3KuAG;?xfT^cjhUG|U&8ja"
    "v1Cm%@Oo$eEmR5c32X%w+Zy>K-BW+y0Qxe6!qS)YO?g&0Q|`pX)-"
    "IZ*?K%9$w#FHy;69{SZ3km6z2a43OhyZ`RZ^8s1E)O#FYy%N+*rBTDg)L`%)l|i(OeMqGu1a4#7jYhoZW^8rFvhq@U{g6dLz;av0h)dX>QXw*S"
    "9O*}Q4hh8Or&nHq0lgYS8Q#^Q{rP3VQk+WFoDXac3a{=neC5w7P5|^>aJcbw7E_aDyj=63B_aTtQ$2IFs^@QvBwhezkK^pV{!s!MvYysA@Gy&^"
    "<4cxz^={j6CK3BhvtD15QNiR;vQPuyi}&1q-"
    "y*6~U(Cz3<T{;OC8<H3Q|lo^wvs43y3tqMRT={ylXNKWoti@sP*Lg$Y%od(^6gS}l#m?B&twD+2)i?-"
    "mtm63hmT)W!0p}20JCdyFPb$;6_)l%_CFm8)$W*wf?h!GN4hd>##25<=yea1_cs#ec;S`vJSwVE;`D_*+f-nj$)PGakHk-pH9;6vdb*fwGR<5d"
    "4^h+fBcSsuSdBIYXy?u2r7&C^x@{>a9XG@fzMOSLIhN%0EL%e#_1q>Tfn7}6m`BT2e(Lk;_3_XcMsAyshjBSb(k-"
    "JzoXs<nv%vwu+_<Rxr#X)}6>(|tew4Y`mxJ#=+8<QFASUf@IVXe{9NTJFs5Wjl9W?jO?A>x!B;DiNCW*F5HBld{cPJF9`0<i-"
    "C`v{v1tpJU(YWWTUs{_Ms*$(}D#uC+HD#EXD!Eigq#%r%*Vya1L?ThtZ1}r3N6tt9_fW6q0AIZbrL<}d295r3@y?YU1fbm!4ANO?8}--"
    "+N$RHNjJ_o@Wjd^(fNFhOSCeO|E(=Sjo^A_h$^_TqYN$r@e3T#!m8DYRii!nYhe$d>0qs_!q<4z>qb)a?IgXeK4OLVBsn8bgBwEI3fy^XY(I(J"
    "LCD3R?x&wC3q9bS`Y!mCmDhlNpWC{8!O${}%T>EvySR;o=c|15fZK&gTZhDy{ed-j{?KL$;4AX(uy$QXVcnnpSJ-kmt?UiXnmpAUp&H+asO%_I"
    "06Ti5gu^(|xMP@1*EQSoBqY~l|<P2uYND9!!vNLuW5oB__>S^M|L%o(q+bIWMsm3LF!~#@nU_hjP;$N91i+=W}dqqQZ;{Dvsr>8<L#nOHnzz5K"
    "!W|kp3?p00RIl@9RC1C<76xT1tcO}(v-"
    "MkIg1N)OhFiC&O4iik<ngHR`#~Ej~<Rg4X&jE0KHZ`*IOl+tw*?lzBr)e^&rZ+LKY>%Ckt*e>pS23QFxsLXhyB#^%%OjN3domHt_9-"
    "1EipGs7kNN>iGOQ&eOo{$Q1}kV$(12E>k$Xp=8-"
    "`Ez9i5V!)52?XuIfK_57)R%ZI=2)Z=6o!o$w<=O+H#ox<sC%ts=vs8?kAVp){n#Ffs<$I&xEJ2D1`f9aGYRV3HZFpce9<3IRnPILy9Gjv&H?jM"
    "s600>oljjs(_v4!6V7UnbQHh<AOf7Z2ByC@w@{i>|0_k3zHMIn@#~k*+72qr}HhH$zWN_$1OH5&?)k9PpX4+&)xsUMCx{d3ZG)DtoZj&-"
    "nIP!1#a_sndWR)1k>GckR+iQJ6Ih4_O3?&}dFU_uk;Jj#O06&UDBc11^ve3R4x@>j#od&y6@%<KQodQl~5U%pUP@Ug@HsEDRfHy19{L3(0VK8i"
    "7-6k|I$UB3#4niDRgXGFY>2Qyn&b)68&|W49-Bg~UiqSyFvcQ?;%-_-"
    "TL;i)?G!a;s7`FHR59d^`pr<oQzowOGTOdbk0KdPSuhshCAx(QXPrG$m}!;~PGb{<uZff}uS4oKmj+2lH7{NOc~m@1;~c&ItQx<v5kt>98~~4}"
    "jbeB{chNzUS3mYQ!j?Jm3VNW_97*bBKDG&ybvTl_VXv12fJ*oUYm4k*{ahFH6WL?~tE@io^rL@gbs7A3Wq}g@$4aeAHo?b3I)0T0;qv+I)56#f"
    "24@0IC*vgG_{u0wfA+ATu+X9#9v`6&D>5cwzHWJfQeuMgI0e=KFhM>Jb6&SY}Ifbq?Wi1%|GaB@V<mPF9M13@x^(@5wrDSGTh*C=LWUf@ds%{w"
    "z(6bwJQiuvDX=up+!z4m&9l!u3R!Bk@O<TcndBHdqHj(5{Lp-c)?F@7BZ8b81)F-"
    "tQMXPw@lxwAi3Rvxet<s;H=ky^%+NW;UyLkZ6(Pn!Y9eRvChlSy_Q}L;9oP$?wP9PgA(p^sLqF9T-"
    "G4F4<v*BBou|IA*$uDs1+v81jw+?6NXFvxnW{?%Mpv)ZkYfyghyUw)foVA~-"
    "q4teXmF+KBD(ebN>Z$Y8Xis2~fYt@wax#Wq7OGIrKn42FuFq>nX?D^Xv|pO8<0Yx7FN_~|(!p1wFlVzrX}XqW-"
    "gR36~0krz^U;E`3Ic!n{aaBfFsF&>OHc&Pe(3$j|e<|HMWnW(1SEdZn4{ix7Rdf?@hx-cYY`2uW_Ylf-nfyPrBn|oR$yaA9=$9;Md>18yfn=;E"
    "37hj{}4x=PV?KLiLsb%=-"
    "6UHwxWtg^3M+zi3rF%vYlqKm*)|}Lc^8+sVpm63xViAqY{#qA%lTg)R9fz)w;m}R4ht(<U?;?y=r#g||Gq8^TAjFv{ENY~ve|a(<{DC2l`*F_e"
    "{PNSO;qT0$KyHT$a5wo(-1FmUtC}*Ed<*h(KudS;srEij_i%K1uC<-"
    "_jwv}>^pH|I;V_y?A+*{Jg<Q@Q?xP;A>J68J!D&@3u7i5Hj^Q?6mD<v5zU)imZL2{f&}n@{8CF+EBV}1?{c3gw%4%*rr9%5~j)2=XEcP7W9XIx"
    "9)Pxmk<}#;rcti(P_8fzay|S)BGgm70GKpeoI;h@rMA<z^Mjc8BcVRKy_B)`io3Erdg@ax8H`eS>X&z0M&469ULc_>cwf*AV;o3`R8y$x>7y_V"
    "L+Sks=EIwpO5foyh`bbGnrle2(6WoJIY^)HMraU^o-"
    "RpqjxnfKUt<a}lvabzUc5D%W%QsM}qOJ}GkC>n}sxZg6G3xvzk!%kyV{+z)1n#?4l@FQSl(0GN+X5BYu=})ti-"
    "$|I$1eF0x)pA8Jz(ZbN<LZ&T(xOdSj7I!W>I{q*?*=Rqm}D+WCk~>-"
    "Sk*yZ8D!q71J<QXy2QFs3e<_J6jmH<aubeT0JFb=>H8b>+tt5>05cac(<tOY9RRba736lmcP+V4j2FN(?n%MQSzT@=#-"
    "aTnqLCLs9SUiSHxbCbD3;saTHg3m{;17`I}F#7V}h`=81|6rNKjVD8H|qu!F6ceY*P={Srp29LYiH0bwqA1hwR-sJ01Y?kek$b&4?z##OADArb"
    "TqRq&C~z9o|vjj=R`vml>UAN@kbM@WPywv8Jng=x;KKqVfAAgL;RJCCwevy`w$JV{o5)zo;WNxi0&AB~0<Ac6%5<IyE6qF@I1wUa}-"
    "$roBqHb<VpB38<h88l?hnuZ~7>sE*bRLaV<R^stJ>1HV8Ft<d_onmPNp|}eaN)`^^EdmIFj(fx;e7MppO(-"
    ";NDERJapoR|T(5=m)Rlv$iMcvB?z9Cg9Js1xFfzzE@@C$Y0wR4?J!HqlNrjg~fB|9i9UH7c~sfv6QXm5|y1Bk?5DmIWLJ9>~-"
    "*wrMl!^D*B3B_2@ZV@18d`R{ru!7dIw7?C0F%G7AxYN+UqjjY9JkQT~kE$|Ux6+m>VxDGQJokubz*@_2{LuN=Va3E#4+C3QLcgf_Dlvl23Zw31"
    "P18NilH!Gy_Djz=hh1bt=_0Ny>nsUMk~ACRLO3J^-"
    "TQUVz<AL$G$iu5QoO?5IaX8Zk6IO;ecbwV##lN4sY}h6FLh`82dW{r+E>y1H7E<rr{(3FOwPYvVW_FaJU#*1!1oKb8CThw`&ETyc-tZ%NHC_59"
    "XSacQhi$%+CWv$S9&YnPSKe9buog#)<aN}T>)-VT!ya%TrN2xb5!vVtBM{^Zlc^}IgX%(vi#8+(-"
    ";dk2dy=7D)U4Tfqll?ca0!jLulZX3g;3x{3GVDz}NDO9tF5p9_+@}x|0g5X446S)FWW9H=2uyd=6LRi<QO&@T_^t8t$i`UE|kMPx?>ZHR-"
    "*8!X<Y<HIH(dqto2>L8r#`0CP_~coI)KxiasZ4tU2DdnAl_s_~P2XsDLwAcDq#?%Wi_DTv}$v3{%QE>ab1PH~yJQoR>M;x6@QWU?^etFbp&nBi"
    "TXX6*v~()X4W4N2pI>6Q1ub~VGudhwpID#;!{?i!!UyjK?UL^;v?9nyrW!JCFmxkYjLgvvxN7AxEz=3AI3ExicLz=fW@qLzmELW>ZP@vDa$?2Y"
    "<>dU=F1GkJk=0hZtx5+fSUg)%%OCL%0d#=p;>Amb;e$6pK3p2+9nBA2V-l>U51C|=&2(o6HKQlN<GRPedkHi|Gcd)yh-gt<wvf1KiFWWY4?f0="
    "31GbJh-g9SJxm0Xf?%Gce*pM)^}+~Q9%1oUIF!QnmdNV_dg`2#4BwZolPU@J{!6CUOd-"
    "2iI$e0X)C!Vys&k3V0kIaxo!3#Aq+qLY)v3Zi=*LPa!mbXgnOFRHjkYrw!@ueS0#aA`4%R7O#Ww|TmfLXY8YY1#2Xz?+?L2g2@pSSzIuPb|R}E"
    "lG(v=4A8$*<)gf@pI+2(*Sh!w0313oR3smiLdop5Gt|GbGC__Rg78g0l(R*$zxI%*EvSzeIzT3!Vl<>X-"
    "EWN(9a~Vv8U#UT?&so$955ExqBC}u^cci4+Bf!q1mAc8LvNFvgp!S9yuYW;CKkMm&A@o+0TSJos0OYcW!`t+b%s55s~Lg3RJ~w#2}2_^LtB>gy"
    ";;<C^-"
    "E%Zyb3C5nX<pMAlKZrHxJfxPsdDqqoobQ{&51rUcOP;6x_R*PPs7H|6z4b?mm8kG;pUKa8t(pQp;5K4_B$&@w$RTT;S<MARVTmZ3$VWezv~6Xk"
    "2B+t9o;DG6nar17)yx7#2F`IO33ihI9zOW2vFU})0jv%pRL;J^dVKzruuNse4F+4R^PjPWJ&Z_h8eSi5O(9E5y6l@UxxOnE`o-"
    "Uv16;2g9T8O}YVkRc~>t)Bu~oGrdxefX(r!48Wr-"
    "2OP|{i?75b;4Y15?fV=Q77>g2BhlmQ`=J_^+eV>t3u7zs{|(`<caXATEM^e3)bRrds6kbqfjD+dJo~!gx)I*@c^?RMBy46Pk~gMN-"
    "_;7<ZH@cHt`<57_>+YwV0|LL#2w=TsLXJm$TVc`%|x)`=lmC`h-0}Uc)m_6Y$X58+p*6$EsNe%+@2-"
    "RI9Hd#)>9T$r&@Gq>3ms6PYpGSG0UhxBFfzJo0_&Pm;`A#XKAZ0()pc?@laoz#BXzXQy<{M{#$AntD6pwWbkx5+OX;<2hwj_<X9jtC<BYpKbpr"
    "Ek{&?40B>9RIC>l3lK&_h^gH$i#TORRM}qSHpf5?6T+4nUJjR|q0^^k4R}PJX`@$^Mi2__DW;?^X@f@JZQ@KU@hEDrwM-"
    "91)8USrFDRfw7bQqn5$mf&q}J-aMF&yO?2mE8zc2^v_?u8dg;aPfo%x_1inn6%+>o!DWE_i`-"
    "DWS?SmRtHn?teELd1U}dQ>_ab2f516D;>_@qY?k#JjU4Vxk+%*PN#bl7<0KQV6H`OnKp`A*-Qj6HG$Ypig*-"
    "7;ix2K^eO~G{HzpZOdhOG#A{wNR9K>3h_;*kO=tdMtFP@FxAboZ#x`dBrByViUbxzArf=xIqgs(%b|Pm&Y|we>WhI6<<2U&bZsmiNt!_bKC3x5"
    "-#`?23vcR9sb!u_S$<1y1FCtXy3LszLN+4>5D;fph#6_&*GS0LpY{;#8HB6k87SwDnS)8<$67C4=WkG?DSB?xxHuuPUtCKlRy-"
    "2~idQVD3Z@Z75rL?~bf~e3BEhy&AcDBvEep52Jf)D@0|!PgM&wXHFIy7)XpFERAR+hfTvy@-"
    "W?5=Dee>v)xZx>rA*iGPy!7jOZTx}s$IRakKh<Mn;j&qs_!5KMmbxQ|R=9C;V@sE6$ydT`YZ?9atodBH-"
    "+|($_?)Ta^i=g0>Y7g$ERwEc$=lv;mNO#<uMqRuiw$gm5pbbgeFIgkd{S4qGik*sJJ8g$<1y>sc!XN4Z1~iaKo}v(gE^Y$p5&^!pE%_mk2F<Tu"
    "#Ot|YXv@&vC4Czj){KB(Q04*%PVzi8b_L8(92mj4O|6UKkqmkF{tO$F$}}lSPKiHn)4FkP9KTlHYRN{ORHG8s{_EdZ{HO5I46dPjE?fM%Hq=Xy"
    "ztcJ__b+!y4^I@AtKUp;ih1W5knjvp^Zno9@Hy@TO__5p0Xt0_=wlj2qhs8SR!Su1b@U?pK3rnVy_k&{Bhb)A<B2aBsEXCqNd(eu3j}l?FG@UD"
    "VX-Cw30u+&(8^StfFUrv^wy@N)t=+>nQ^HFe>}IF<Qfnk3~gIgs9nD2B8Pu!_{xf6nBpwyYi)&y`g4CDc_@Meh`oA*8cbvD2Ei~!H`;(CDzq!t"
    "e&E7Ls)P22%$E->nceg2X@>UBUFveoT#!0?=XIOS3*Be?1S_Bc`f+?x+Nc`7Tpvs5nhH+rs9wyV+MA+-2qX6Y6$75>(C5-"
    ">NX`u`$;#zFj|4H;b|NG`FJiAb4%Jx=@!>v$n_Oy3Ku6S0&33|_pVXx^p?IQ(OY-@3-C-"
    "LL!#|Tr0y$%PEz28t0ScKxGzSNcWJmqMe=7cH0U}p9R)YaCr{eGA<EgP$?(fzZ5(R#tlMmuI;rv`AQ6N==@Knit<6Y{{*Pv2*O#<lcmxGyeG8J"
    "E0w|v_7GGR#V2)cSQzVc<u0|EXkT91@8Q32lFo7^KRM{1#0u6Y6Ze{_f*I$?Su1A9Y**YEm9h)j8OVuOH%~&vBPn3Wk^w*0^-"
    "E7@!54~*E0Xsu65f@Outb)3!#6ScZMU9g6QJx@05_%q%xzfr_&=s0VgX-#$a+yVgx-"
    "$S7Y9qL?CDgX8FbrunX<<n>2jOMcRF{TAP`s+1qppbtOeRP=*B6EM<n7k7puu}-"
    "`WvNsVsirNXKEU1<cuEV7ZnYQ(j)l`f!0jMQzdEXVeid@K(h;#b6|bXn9)IjP;>|mXo61NM!0uwhB<G9^JCTJI0hYJCQP@b_?_Z6G~`I()gcC="
    "A4jQn3*T{)r{r)oVg|i;%b}?)L9LiMLRr(r2vv(qbJBT~O*OfQ*+wI^Y)HeeDeW@NHa7#QI6z8UZV7*b<s$7#*(cT2MQ&gW$Mrapzmj!8B}itc"
    "mEU5?c;txa6N-bT*iPnSieLb<G^c^V@#;;W`~GlTHi8G`uO4q#cRWCLQcoM=;yJsa=_Q=>Yf{Bcax=vj1OPeBn8^9j@KD!BHJ=I1d-"
    "afVvc(OSJT3K6(0a2uS(#^iqjbQndxk==)a#8Ne>}4j;eD70%rNkT3_>D;RH-ZJ6jq6riHU;kEVN*!3>vy$wEksdQe3<45g(&V?1Dzc%vGrBbr"
    "*5@QgoQIr<z(CEsbi+Uz&8$EDNG}9du>8=iKNikLIwvNLUidx9vd^i;`v&2oY~dOmS!RlF=!4=?+tYO<GMHlI1EXaW3*$#zk>pikC4k*(-"
    "FV;Lig=5WIQMD=bM#PRRu?bzY>NSuAi4Yo71=!N|GXYH^3h>$Lte`oj-7??_qw2^w2LoCvO&o7{7zd!aTDfqyDYz#6TIfX}t8J<%Q+q{?(n-"
    "m4{VR^#6ph1FdbgLrVLYU)k7rCmxZg3HG?oCupn-kf8I;D-yS{P{vj-"
    "8zSgdb*k=MNZ`v#e}VrLy*Iq65zEusmL)?6RNJnc$7^u@@kmb&kI|KYKe(fk<&L@KYj~^LnWs}%2GISJ8sFXAfly^aYojQ6c%j&A~dOp)=D<DO"
    "${zidFY|sNmDq4vAGciY5uA}SF9MNN;$94xck)ucI3G25BZW<PZXbX^f~<)Y3+bV0CLQK<6)@S3fJE{Ic0m8_hrlpS9~Pbw@R4qXzrw%Y-"
    "2}v4i%S@y23P^Kh2d{fL06LbWa)2^^!@d8gAdZ>%f$H_DzXu<jR2DYu<UB)Nu2);M_QZLMLMFeprdtW2>|;M0ND!*LxKF{9XrF5WyUOw*;~uLt"
    "J_)sDMB<-"
    ";ZH=V7NvaVlpz#GRCL;`lI>XgweXN+*YitC^~{%WA&%WYFB59KuxSFiQ+&=b^j)An05_0XcchL?P@7yWaNke$lC&*8@mT;S87HV(kTdwqn>Hh("
    "$(tAoLa>jh?td}jFn7IwSi+aWb3_Rs&ifqAK1@3Ak9_;quCW{ZpOo4?wSYaGP8QA2l@*FOhm$G<f_Ob8dSiC%4MUe1q)pDaB8m$cfO{XN<bYXe"
    "PXKs)@Wu=at#zwcXOB#=5w$G#v8Y`Tf$*d&!XAeaxCz~;xR1NsL+1^^OzV&{4MxeU?<Bg5br#>U1V*wYZ>3L8;JU=&<|5UQjYPF8&SnC<F+w@Y"
    "TvtZ;af)H!rj$)=pR2Mg4ne>a?-Gpiuz39yNax}&J2h}yi>GUaXLV3%g6!g>Xxpi9C<M9$aOL|iBi&1_Y6?dLvIuwO@E3T)h3~Gp|f0L4$Ov-"
    "j$ID7lx~eNz;=X}<p9z+?;i}miD$y@JKX_hED!{4oxCl{k(_TsE5U@l-Lk5$7`Piek(UJuszxrWt^-"
    "FwU4g)MKN4kA15$5EP~aQ87$Eh{9#@3?OS;tA10=IFFCvbS<<s!1qzBU_RS(f>$2D^aYvMqUAd;l=tnri}KwYm3#$Z9rRn_cW>sjM_tdOiQ;j*"
    "1p79{pbyZ3pcRtsnKMH3~N{eb_Y{Hm>#cfR$8YUngszF&o+gnh1v-$-|Os*bdlcxn%<JWBd@v-sDh8p(v?<z#-"
    "SK@NmP_0)JOL|`KW*~#1DbWf92cm2HvH-"
    "<40o}lwF$j*$=sY)B=7y)Y+v~*Yp7n?B{_N9*|vL#J$hp=WpjIJ5eq>xrjRTsbIJvXGFnVoW%ek5b3YLi6oDYb1FWp09oEBf&t^46Cs8j`xtyi"
    "D3B&X(q-W{*H3a8EcViwY@@$y7k5>Uri1t`ksg8ATxAg9|A^Ke9ZO*O~E@ER~#abA_GL*3et-3FuYVP<Eb^koYLoP#-"
    "AmB@=Oj1Rbf5cTXE`>ei-"
    "+tjw;sFVrFnl{1TD8X{B062S^3?#(f<B+;GtM|X_<L3pg4olmtj2;R9*6A$=Hx5gfWLxBXU)~jJ&n^6*O!tS)`b~o$r=H`mUjbvP8IVqk1o74D"
    "(7=?^xm|4|FS@s?)9w#s5xX<fpcc=V-Hd@u#R#y!frR`bu^Zb#@!L}X~M_+x{-A#o{GrnEELs1rg-z;w^>123Fq}*;kT$<Rkq-"
    "D=zl5`vb`J=Rs__2D1MT4F}{2@NZdTT%44=i(Q0>mx562O{<9MA=M>gzMdbuXHSW})q0ZQnR`c&*)ppghEPzquHbu!xuvlu%w@`KjipA_(G^AM"
    ")4wot(-ws5!H>G<RH@wckWBXE>%2cF&vyUv=Zs(5U3%20YnH2~=1Is|d^~NBuNvW*LB`Yr9Gn$4Zk2T&;-Pg(!yG>d<^Dlptkgm#3!1_3-"
    "pIVK(HoGhIJ}Ci={gKJt|8F7{@5Ja5_%Xj&!bp!0YD6i0&hZptoZv(D7q+DDUaPfiRIHb56pR`_{uX*NrF7Kr1zyo&pc+~S-"
    "hh$X&`x#J~^8(dT{nb|=|hYOH_#X^y@r#VGb7HL;~2OAxlL8QkXx&CFSj;K*Yb;Jw0+=B6YhhcoIcruyRW|ds@*QJPI(RyTfCH<A^X+uc2b!K2"
    "-T69Pw%L*Pir*xw(^7J<&S$sXjeQ5Kl#?uvR(u4hMi`O6)%|vjUB9#SX-"
    "+a=@Lc!lP50pkcn7cV8ikOfY%XV$CQu~SJxDrfyHR9YUsA$ZwRNiPX{!U;Tnk3dAnwVru&?C^tT#d(Oi*F()5F?ep0~qNuJV9Na;oCYT-EI7i>"
    "X_uwbaI%?#`U#H=#rHx?rH?XL#iNUTQtR}x;eaC`KaZLBWic<L>KFBk!9y-&q@b=^Kfca42Y#Hpr~1XQ0QF0BS2$#c&ac&Pz-"
    "^<;0OMuiL^kc6q+tJJZkxbuBkI})&oUi=;(16U&ZQ(XE_0y((#1`Z&jk7gO=ztkD$_&07c`!ZtUq&H{Dhm2qV`df#yb&xwQ#WjH1b&Fnuv)MrR"
    "Vi0fS#UoiDbnaZoi8Dr|wl|BQVZS!nj;yYr0KRTQ4H6(w~dCKu?E7niZp$0Kd<j}Z}Az~V}bYCf?#>;bn2v{%#45NO}6aSTg<xUsmGp)<u*B8t"
    "VzHP09ewW!cbt;S0K)0ZSSH@!3QaPD2wS2vOt(<iwsXw6wLLt)IJmt<Njk}5}Q9xo_iu$1mt9*cCFC+~Ko?25|_WG%>X6?4-j_-"
    "&>kTg(yWr&tOGM>kA>@?7mX9$_sSTK05bJ5$I{a|<gpGgN(+*%#Pgh8RiR3hfpe%(W;}DJv6pHLrL4XzY@*sb-"
    "98wP*=njy=>FUp1t``Z{1wTF5ToX3d-)2&k(eUp_`zI3-"
    "zp;cRki@;Gvt47sriF$7lEJxzNdU6wBt*n~w;H5~SNcrdZy$qt!0)>n>dM#=P8pL?S8KRtx{rNK=i$N8J7$JI2>SkfR=cqyZS;<!rRFbG86ra{"
    "7?>2A}IDgmP-yXjC8fTTM}`V>+}$N8#rO4TenAs?DM)eQ?jb#ZFp`g^oJ6qRg=mRKY*r%nPjf#G2{o;RZp(}CJg)91r$`5BdY%<ZwL+VnZUmdz"
    "$KTTE!G&TpY^9$S)k3+6?UyJeSgky=Lg=yP5)9?8Ubh0oozxP}NK)1-4CF)e=<&n=?C#b?ySH{RlVf<$v{odhGnGm58HN-"
    "_&%&y*$=yqHM#$g2HHWY|S?2rQz|#Pyn%QQ>nD8ml?D@Pg$$!Uum?KDGXiY*!G{X(?L1c;vMzCGqLFp1o4yh~}J)La3EbmK0QIBlGB#%NQq5bO"
    "gpg$F(MB62yxhk0Ny|+?(}HrDwZK!pg3SkC7c}D|Xe@j-"
    "xh+n&>^~R}z^D$);CPV_)g5>>j+_Y{IK?F&1^8qSHLz>EResD(I>Hsubz=6eB~#hu&==b_^;lu5GtBnR`fx`AC+V=S2>p<?vq(E1nwZgzb-"
    "LNS^c^{B!%Ks!{5L_(LU^R%Of40{%D;4IA^%v~3p4dB1>aMkViuOo$R_ywXtPmejr!f@=5zLzDO-TdXU}p=k)*X%et2cmGj)#QY}s<+plG$`Nt"
    "Ow&hxZG|+*+)~xKFauk+rD4-Wcg;6{XfH<O1j;02MNIry2VCu0x>YtvpM+qGy!7r$w@-nK%PPg{cA;xr~txEVIvY}R?Ok}-"
    "BKUGis0tTF@DmM?i%6=};`bWb415NU}x4&rw6^#nIES3782SHd4_RQ&Cf4Z6R)x$GNHoaZ`MaB$_qUkr*uPBT-"
    "u>Q*s;e*K**MfSn1!#q5(y|o1>wFGHqp=5Dhhu-X6y2SBS|)x%pK6BnnV`MJ+?D?i-`d>!BfF2<-xKn}cFFp*ZtCsbLCQ%1rG8Rg0Ab<`Oj-"
    "5@7-U&t4L{MKRM&Gi%2!1_SW_j(0?y{rkEo=lyUP(dQsj+nG#Z>slgK2WiN=Syj-6P3RkIwnH4T*q;PHyY_-&}EoZeIy;-"
    ";Z!e3gSCZ$!1j&8qN~H9J;<5alDWe;L)@wG2e&{lUrO@>@k*tj=M5aZ&<oktcNsxI)9WNPUG4Q)swfnJCnWx}~x`)5EF}Fof3A%Bk`#SDYz$Jb"
    "?S6yQdv^g!ZI|9fVD-"
    "62hh6KY7e6*Tzmzv$9>o3u{?(e43<Fsu8j!q)v5L9a2POs=c#nC7wD?;U2u8h|k3ch^ZLDTJi6oaB(8dR>0v<v0WDAA8%&;AI7Z5oq3c<SAMVi"
    "1LF}vR~-_-+Xf9!BT$+7Ig!-Lk&*B)9tk&fi>)MO+z*njH(NGQ-"
    "21iA(!>*QH>`N0PVJF29^6wU>`w7T2ogCk4+})1qi>ebRRku@<F1t9baYVEmpUaiH>9aFjsq1^ZvxYu&9^<TBcLM9W@5?%IO0WQvIQYA8ZD=yq"
    "t>9|n_33^Hd9TmHI1QPwny6+T@%8z<q@ShWXAFn5-$*AL<4ZCw|qmd>Jbyxz<m*sDN>-"
    "1s~ie+ngDz!(kkWT2I!zA)ATD%C%ie!iLrG+uEk?7AZRiwl$E*a#)bUoAqb8GyT%R;U+%9*y!XZ6CGAuzj??GWM8Io;^_X0@a(KyjdhJlAI9Uc"
    "?sR_gS$UwLuV`Yak{(<0z8mi1`xYV5RGt_;6n-"
    "}?T=!R6LFD{!wL<=MHxv7>#Ro{~+)X@ki`%HdB!4(lG!cdY34slN{?QnrNUrnt8H0N3`LD{NC4^b(NEWTM*lg60u=(MK6W=~H-"
    "U(L!da0bJZTZs)r76!#5qtsngv%6LtJ!U&Cvs*zH7U+;?8VzW0)?U_#2gHV@9+DFy;!Kw9yo9?U!7PP3w3%{P%RgERbS#@qug73=iAJOV6)#ap"
    "oSUlGlnL<`+0=gZoO+}do17Z69R7v7;K{2*i>CO@v7=_MIf<**Q<+R^OSyElyF67ZlrW@|Ps~U7Rvfl;kNhnvJ#rp)^VDCYDZ=pSw2JIb%W_Sv"
    "h=V-DHnpk<$AP^xw?(JO`WU#Ev%ggpV{w4P7brs0h%B&FO`0ERw~mIwDf*3gjYd+*RG@?uk&p8SXz-"
    "K!DAgAUl^j+1JyDuyNsWk(nZF*QDVOW_OT%Zq;TGh4%q9Mt9qkaOld71|b9_e2X(*M1QQa8I^oRKR#VKxA8|290EDQ))invwi4#WMBog}iTGX8"
    "k=MA7EPM$F{+p^PYtptfj4dM&=VUlwj60Y>lfydLq$BxXjZbsH;m&d?!VmJ0amG&YR;qTw6X2hz+}Axcfz%bbrA<ckGij-"
    "@FHgy<1GXCa*;<3MS98l2*O!<22Q7qI^zW8hU3y7gls3?|4)he6e~OHYXrDFTKy$bUUKVOfn!S}B+&!^UFoSfW#Dc=mz1C$sK9(jTAS%wlP(J;"
    "H4|703?ea9h!H5n;aRmzdjz;Ok8hy-"
    "g}8o(eaNnTyRTSM|JN33mC?uskKKqUj3PMX*<qRPJC(K7o}zG<&)z%iqtG8&wzx4Id_i+m*nG#DZ{no5I0<c{5V|YT&+#OgyHAJoNsjHIwAjUJ"
    "{E5AVY`&Nhc1yWB{atbs1lTQF5chHfd7r4Uye>B;sdV7+OyG;TVT8M0ITE*t|~)CrI80hisp>Q~SI~k0{PjGMb%eZ4tClYU%Dw)nsspJ2vXE=b"
    "GT9&_E1AhF*`7L&&#^XDMTftDbI9)eaMOcqSNOI>|#;x7F1pO7wZ;hQq_;C@}&TDhAm$uGxYl<*G7tgs{VvT6~U<4hFH=pu;*}Uxpi#wgBkd{}"
    "-Rv7+i7PF4};6j)h1WY{uDJJtxVsLbObqp-y(mYdVdFvJdseBK$x*n#^E&=TWO%b3KF+Ibp(<b=sMqMR_D;wVLv-B*DjFK%_ov^_Au(;&J^OO-"
    "ao7bF;%osoOT`<3n}H{ofvv*_a97HEco>R*qR9GF(=BlwJhg+>RPJt93t9e~2Muty0NVib7J*_T*V45=SzlG;r00V)@C=P_NWHgs(0v&trYJdN"
    "Q(P!O8vVED|n}mHWRKys%a_M2pXA;RL57ak3QCsx5-<u#r-"
    "i3S&^9%D#1&zEp!Oy&o50W}~enUFrCH#IQvmt~v9VXkiWmZ3^@;ug&NY9p{I+2j)gMNx3{qr|7KB?P)g}KU!;=1SoV%89Zq@y4%fd_!`t&v+5|"
    "dR837B8Gcn|89utG-VMI(4$s19Dv5k2HKR6DA8=ffL?yeSMCnGW#DrW55{skegM~y3T)G@s!=Rx@zeBn^On-"
    "2V7{=vJHF`3N2r~N<2aw7RkiL?0v0);pX<Wr6`aG^Bhw(!!@l6g55_37=)Ay0u+wokRrkNlo1!I`;Je~KjgM|?mrV}p_N2Ym20F8`(IvzSRAXd"
    "2_MG$)vxk!{PiHtroJe#!Ys7jwq<Y+Z1J;(GdBo4NbCz5<r@bfppfxf+Y5{jZ3JU1H!w2@U)X7oUxOv<2ijZ3pC53;ZD&mElOfN<4jrqE&s-"
    "P5Ql@WruUruquL82@-"
    "vjfbaQYb=FF8<+DNh*HfTesos|uGeEEDC86NKmEmP=R7^rB&sLE2r)+Pe?1M<uoA+$Wt(*vN+@d9@`BVkcTJk}DH+|^JQj)McZ(*0;PgklfhA3"
    "Kf5|J;Qkj$(&7#qOV~stO_IA%wccHFaQ{B`)qkJ`*8DQ{?pWoo9Iq*_|f7@33p+u)XzUrJK7LG6@1r2CU8=ftvi5UeIFFy%k(LDB1A9pYgKO{V"
    "?2%R6WDt7&xk(wD1Np+a#)|aBlwVn^;T9=zt|2W39I6YH15qyGG;369Iobr4IOtkB99Q@ZrRK%L1kWg4TPp(4nm(Ve{0?VQvqhe`U%H`QEh1NX"
    "N1g!5**3)WACIZia`m527wHg%ERtjvXEL~DwxM`@Jadh~to;XQ;wTpvbt@lYAv@r;^Fkh+Q7Zcx6XfnG1Jph3Qo+h%OpQz!SU{?dA%)a}OIl6U"
    "Mtb3rORKFr9WddN!xq6eSi*5vmmIrMxO&Tf(@nAZAL!}eq^5e&k-6P<b`N$CoEs+vjR*^QEtz8%`<iqm!Drfk(4@UzbV*mC-"
    "VU@(1tMRb%G;BoTEFTR^&>VOL!KhNrs!#w|hAH1YXPrp(+&vW<mWN8R-~<b9p%Ip|#$ce1zS7*$lR-J_KJ%y~ir=jyquy%>6b?jToLtXzc=2U5"
    "f(4c3byEHqg0f4Cpu7=1o|P)C%=T$kN`olCtQ(8-Fu!#tD-)%*QCePdTJX=ar-"
    "}#8gXb0qA;x@|NsQ^qktqmW*P6{SY}QTL3;uVxkEkeW&=N2sCI;@H{$ycN3K_}el{_zFjnaN2hqh%W0ggE~#bh%IYt#*_#}DB~I$%jVSlbh2t5"
    "O)Md^szP!4u6pPHG=vV7C=M8Wp~h2r{h9Ugb_J^_Gc{pof%3K)W?TIM?Q=={qHPL6=k2fNQ}lp5qIMbo%lz7)dTOSF8B<n9>f_S}zus|48GxJo"
    "D#4FKvzvU8Bpez*c1B_C(E72EE&!^s{vx%?wegmH<bGNzr0AfeC73q3c7@w|Zkp@lxD|u0hO{JT9{~u5G5yD!y`5b5b-"
    "*B)iHzW86>x<WFoxDxA{IdX42t41^+gs_@{(7;0{@j0)exy%6fggJf_8j?1dHXZRK#FR~uN{uF5{{UzC>1@fIpi^M2vjudI0Xzuny=yjO7`H0I"
    ";yuL#}h3-i3PtOWP&z<pmRVyVa-"
    "J2+j&^6<%K=A}jRvRT&S0h`R>PpVNcGAR;EYB#<*dubUWs27Z$_cwWm*>Pn*ziQEqnX01XQU1xBh%nsl796>Xp1Ptnj?_>HL6U-"
    "`;TU<<rLJ$oL%s$<{=wDE>jijedhFWvs)M&kf0PptFD`waSXI~)SRwFAMH-"
    "PISR|8=QB+-LQUls$_F#{k^ZYp&3<M$aTmLjSup&td0hge%}@<(i^KdvM&x*8o&Z-ShdOF|b#3#2C@T&T4A9&O&p3Z$Pe2nqrnO^N+|KQaB-MM"
    "j;&1@JQ&&|atq%fR8NQIBltpuo4T7@n%z>9?ohXX?%fNIyMe^{atRRwu5MeH;r{_szlOTWO><0YY(~IN@1q>xC!`#a|G}!W1w~i2M?F4K#lLXy"
    "!BJ8w09XVCxpi`~P(j{5UlpEez)T6GRremUak=lu~XVqVjqY#C`74^NoYBU4z=6aAA|K6Dvp(98K1L{5V>9FsRbo)cxr*7Ds4fgV93BeX&!%dg"
    "=s;Cv_fa3jFw`7X)v4}BUJN_x{pwwmrkc334Nx`>EU_>@Q^5vVOC&j%P+(!knhY$cL#C>T;4VMzu?fHo+W?psp5nw1P3{Us^E7D5Bbi~ZeJD}r"
    "jx_!rO<Ffx2AG%kvSyn(r2WinAFXRjt0c5R4@x_ai<F}Rij!pWTlC@_=RFD^k9&YJe&&)g|#)i4%5+Xu_Ddj1`gu}9YI8#jAO<i76qgD2!iH}w"
    "fl-SmjEyyQo3}Xt$F!I|ys;;<$Q>)ogxvi$d=QKVhWOv&xGjf%#l;RNrgMfD!@)cK+k(Qp>wj_94R7-b~+#b^}lQ;=g)>BmE(q|-"
    "!C8*HtTSj&3J0ncPe<F>`luQLP6?RNfIV9pHi!`@@%cy=N#cjf<T96r$bUmbiBK2hyyywDb$}jW?HK1>aHlURxh6dfC8X5CdG$8+>`x;|@G!BG"
    "LC=;?>nkteYu=OD0-"
    "Hrs#2lezk`9ta<e5da3QUlP<PD4Ts^upcnnj#NsUPB*{M02EHxf=SR)`(3aNP$DacHCd4!XX9W;dL6fxhTvyV<1gzl1^|7jtDo~#l6PRz?l*x^"
    "oDR)hqbh-"
    ")j8=_6_709uaZH9TIQ9I9pqz&<wY?a2S$wJa`oJadbtfN5mu}riV`gy$ZFl35qgDEkmWyFC3;TV4cW%7fS^|5t`XqoARtlIiN56)V5}6SmNkhK"
    "fUvvd;6B=+7^bMZ5aD!5RXCzBn*Xo+b~QeT)?9~I2iNaeLSXQn0WAJ_on4RgU~+6M5iR36f3NrbAZRcqtELLkiB#~dWh5&!vg3Pmv^}CUnv<=+"
    "I`DVS$;rk;1SOZ8DlzU6)~trkg5k(%4P8ablTgNdl+1Dv2+aSTViJGRRYv&IdFHIU#lG(HOzBqb^m(rMv#Vb3m1=F%gZYGz%R48y0Ot=u2CMGE"
    "rrom|E2sB?L4=P~OeY1;(dSI@prgpSde|JsJf+ZLg%#jA3rgK-rZdBZ3LVO%X^<G=ezT!jLcR>X=m~TDTHUHzNGC+djF6A!-6!f17aIJn8x^9-"
    ">A$|tEJ1D@NupQDBM>Wr`(JGE%p4>b)taxFYDt-~fDT{GpG`Zmo5sm-b_BSPpfZbRPTVPUZ%b?x;v3|0ikfyRKXQ$L;j#BjJ}YT*<G|M1L>QS$"
    "Ch?qe{Mo82g1~@IS6OV0_7qf_P(47F>@|hD9MlC(L8n3)2l>(sNM}e&dKU8$8pwgihF>A*#AUg;4Eor!h=dAZ1fjW@g3i|#=EP|hT79=WiwshG"
    "30q7u+AuWe>d0TUhqEMoB))Vz6=Os&Jzo36IZV6sHrb{XdRv{1+L3?Xwv!)*DAD?XUl53MG8wpByQOd(G?`TJm+l(7rns%o$e?j>cZ5-"
    "OOl1@4&w7h}+J9LW9rMc=`EcO*(*R?w695&|^N?;MZO<afx)X4o=smvuZO$CK(k{33)X=z!5rN8!%Mcemhyzq-"
    "bcq;pR1YgEliSBki1IBLcSHCQ?T&<s!_QJ(8ar6PJ$=xk0?h@4ALEBzEJ~+98sn{m_Q>ts0;l_X$7aa-WS$H2z7%}jy6fcitRY_U^i&$+(a_ah"
    "8crB=<ZeQfd$BxXGz@kWVI^mV&g|QaM{B}#$fup#QKpf;K4|$lh;x%tvbEdHCw$X^SH>eh5X8^wz_DHmi@o7sLzGQrgt!JB!PpcgA^z`Rv1IKU"
    "x#&=OJ3yqxj8fL4(N;qBd$DF_d*q{OrSyF27w<xKFrwU9_d4F|<Mfk^u9XAppMqG|<1O|pC<X2)X_-"
    "y*a9!iUphXy70;7oW;tQ%FbZ9yuaB=V_h-"
    "c&kJt&@_43E>eUh>;UeNi&w=k}wO071zPZsad>+baOydAhk+d=SZOys*B?enmSG0h+vDUHCHzYjJ{senUbjVNeJLD2<r0Qi-"
    "={BkN`h5HM;5tk5@qnFrA?h%q7iD&f7rc6*4eE4`hN533Nr<TRTd5epLnKh3gA7||=F3414X&SNl+mzM8JI@>+^wLe{SXpo~vGF^1TYN&;7@TM"
    "rW3`M$E_OzcFC`-"
    "rw@n~fPlQD9Iboh>Uj48r;xI+~IPIwq8N1wldya{2)0q&ugqz^M}7|SdKn_y{+8F7kY6M){L#;oy4D=zSQb0jfmi{6P!k8MQhwtGZGR;s7Q8#?"
    "+^3Q+4nv~xxN-rR4eO;>7cs8TeoNNA@?8fX`d`W_buS421z+I<rZ*sZIkkgn4WuvslOMX^~RIRF&dW=Td;O`Gp9?gkXHo)AG?wbx5g<T*NH;46"
    "G3xd5>myJL0@h$P?9r0W_-1M0F{5mmt4-H@J2cwH-9?vTkmDa=SAs>x}8>Y3U-"
    "MvW+3fUiCJr?WjrAPuJC;MKO?chv&$4jiLbroJBWkd&<tVSOrFVYvQ`7`O8)t>|W#AHr@Vcv>;h8uG-9y)LdP26tg}!gDP-xC%RR5;7SN;nZ0$"
    "*n2&)DV*rdkRo%}hNUmDDX;D;{u%Utdtd+P0w5F@c`JKnL2GkrFCIJg0ns<+SoPAc3lT2`6d#d4LSR#k;ytWy$ai~y{Fv-"
    "b26{gIU2M%35&|TbT>Lv~lq-3s>^>`PI{I1wiCc$v#>&GLZ*Tqd>v7^--"
    "{j3*>bso>ODmgB=#|uMDfjwk>(aR6`Ay8N+i085gf8&zv1mWRQciCvm*2W<eGri4eIb-"
    "f%#D~osWmP!kfz0?vYrn^nM*Yqcc1#Kq2A8X?k=666)x0OzAQ0f)8`voR>Vp&FoCyNi6PcFHT~R3E9wv`y9dpb$}v@V+nkaC-"
    "(%043ZmWV=jl_Wt-rg9o*E|7nCR}sVj5)-P#v3xOdKQIetVy?L!B;tcw<!+hx7WPSzoM6qc7KV-yA@4qU?1%<{+wi1%$_?`U=h?$@vUnk#UB13"
    "lu$S9XkB+5`bUWixPlSx3Pe%U^;7%VJI$dS%+6aNg=R=jc{ht^qeP3>Aop*knoHIG_|%_>7loKSc@Z<sHOS~D%4rl)m61EWka1U-"
    "JrPlWsScRMmcdMt+&3@MhVDr(3X#BnQZ*H{`{$eNEOOdw<5>f)M#EdAcr(#DY<s#?=H7%*Arlf*m}ZSvT(1KfN}Xw#1UwEA#D}cSGQjU=LcE0O"
    "Ei)>Rv1dQ0cUKM@BSDtEr5!VABi2@e1p+a7*z`l!}WS#w-"
    "{f|nzls{dP=<f{7~{QQrz0igtN^RwW>fSwY5SBo0BcFG;PEM%*%W{qPVvBu^gzkbP&nrxB~9D8)*hSf?)D}6xV)CXzS&6?f<|cODh&PrY_jjZR"
    "b^1C#*MCX)C3sg=u({u1_FXI4fMQOT@!;H6A!;A@L%?xaPhOhO$G;R%QK_k}6pg%Vf~o^pzZjX-LQ<*1@>$SUWq!588t&DoZVBob1xZJZ$P`W#"
    "`IMHBMak=-n`pcytlK1N+X@q<q-7F47aMwT%uXOWixIoErpq(e?q@+LV6lh$Zqn6_G&NU=!9EYr7Mh;O=DOlu78f-"
    "CM#b$?Q5g7Ns_I+sB3^^`sp!*X8QvCs&kG^#UNUU_%aFP1or4dkcU>NRc?bhyoanIDYQrK987yTb?ZTn!SCCWCN~VNJg>ciBNmP`q>R;?HD?-"
    "!@zw8&*syu`&1~R{pmc`18<3rUe%`eAm84c++xF(`Zwy+KDFDD63}&H#OBtYzDcXf8kfV0RJ%R3>Xa3;Bl4^OhO#`QP6XMxX_=FBd`k;iG^4#5"
    "24_HOo~{8a`7qgh_2Ej`x}6Uzg?zWr1f}pQ08P|qyukyt0mGU^Z}q6w!E!LZhQOi8)|}LJ^tT<VF<YKtvrbMU&a}DJ<cK*t0IaK=1moIHef_o9"
    "xwY@A!2Ov#CoK|6mTO1%_3Aha;SmUu7f66}O!ZRq7|Kcr%Z2I}an8zYu82iR6l=`YZbV5U{q%3va-3MvkRbp@=dm-"
    "Q6mEE&<?>IWQv0FKnec$3hM~nyW*UNp=Rd|LQF+g$>Rh~XW-y)i09sw3nnNOS;8-EBfP#$DXK-OfwZ@3&9<fRDIj@?a8i6ZNcMiaxwr}XpdXet"
    "a8_pD*^Kz%`$T9ly%IfEpeR{Y@Is20;wCTx>!vcv>4j=E&i$P)>g5Ac4l43jNs8*%Ig`1bnLr4<CYZv%iPv-CCPL3N(iA>y9ZFI-"
    "_(mTorq6PFh3?L9Y;&JWU5n9q{PJ<F7Eb*812dngG57M0mgsr6s-"
    "0QWB<mC?vR8vQPGT>8r!%}YAeXhv&tW9JSIox&r=sDFHfJRDiZZTKMLt6JBGJ_|wT^K0_n-D==UN-"
    "}8?bbc|`KFFMP6|4D3yz@V2~y2D?*)Px4QCXi<#`2pXQMo$__U7Q;m?2ptX_s^(Ly*1h(0(N<S~U`<2eqJRPN6l1C{rvzd3lUZ(i|jNM*e(HrY"
    "R!-pf$X2VJa}Usz;*<mNX(%G=x2uOsU^jwrpS6cw5<74O)K^M-"
    "+pwwtRQ4({kukeqNN71hB3K1ZOQfkyl+8koDJ(C$}>(|HDz^(&htsr{Tv{Yn!*Wf1>2w-"
    "7b$=u!_U#dkWTJwV(({G}fs`sdao9<FyHp_Wqv_CQ4mIEP9)x7DckGj5E}h$nwVl0`wtX7Fc7;JGEHC;uAQYW)tKGD6kq1xxM0QpLGrLe1`Gko"
    "_kifybx$(O8~eTxFYa$H6xwD3wN?R6J%N((M%u+RR~vpvIFFfy!@f=!pM86Q+i#T^WW=y9dQ$l{2O!qKchvH689GDaju{l4&3xzG!Hx&1iD1oT"
    ")Y^kH{XdYK|TKbF}X$j(?Lyb2r}h`3ej+uD(3qqAFi!AgVuyki_~9P2PJVwW-"
    "n6MdDRdv~$%*^*w8Rh2V#xoMF9cY#|9MjN~CJhPTse;#Jd@5iF*ai*s$4K#P6ilP2SB?`FPtoE}hiEW%_PrDa&I(wh`-"
    "!8h@1bu1w*9sH<tX|4~)ZvI8Rws_++YI{|>i0^r}?;M?pvf{Y;)JX!NAz11oNX_x%rG*>eZ-"
    "nAUhRC}2wARsCy$LItN7a)p@{A@HJ`gOg5;T!FmEcE-rF9o?f@FaZhc-D?-=Yw7u7sN-"
    ">W6Mx5;g@}<f0X;P}R|&!I~wa!8vkIpW6zN=;XTeES>NZ>B^ZpoMGxc7T;0%N04=PTVz&ezq~7Q0x2|OAMe#>ebW^l6l+2IXU5DS6<S&(@;49R"
    "Co|0&&ywjSVULLdehT4yIaC}nZ8x@Bv2pX6Sm;-=89DaW>OLmf&H`Gp_h=H(b`YV^=sN?F7d%bS7LQZ`NiarCW5xLm-"
    "%rUyN(;GIvq6{_A(OJ~$l}ZAht#iJ1^gvb&6U)9HAh-?f?(Bmq)ws;6!z2=gN&du!^;;iaHdeu{GV`+(+dBl(_csyQBFM5n-"
    "^y!EatSjnfB5B48amvxD4|aOa^AMIV*rdy04FNfK`(?e_q^M0l&tduDoESc(7?y7Vuye@dAbYAF@lCa_(|f0`=D~ojaHkyy;$BA2W*{Q!kD>n("
    ";}fs=HabN{0kG)>62(z!A<jyF;jvM6MK+CZ?T3_&TpA@TV}znU7)1x1HGN*|+HUfV|F@{-"
    "htlQUB=c_`6kobN7HxP1Qu4#kyqlRHh6J((t1|#JYl&nkpo1Wag|O`-"
    "m~&141t_dS~!X1K9o0P6S+G#fu=>zQ8@Ksu+r?PvUv~o93)Aizr{~jKV7l6Lg2`wCLJAaN0{R+Hfxs&eiUIAFWGER5ZmL2-"
    "KDZwKy^V^%hO+4alKgHLHXj^zl(z7!1IH7!E-anIS$_r!)&c$1|7Yu10T-"
    "MnDRMU6RB^Z;H;B))?yMcBoyL)a;t({4wjY8_yZ()rg+BYKmX>hp@)x@aXg#<;9dZg>!i4rxDX><Jjp>)GTyy)=VnRcyGiyIhzoxL)<RMUFCdw"
    "nZW=-2)ROlO_)74lG4nCfFZ{I#RpZS!gD1JNXQ3HL<dzNxCe6#baSCpX*zCU8I-"
    "DsO5`Ke=n<eol1Q#_!5)LQNim@&aNOpDH=RUCqH)K|Ywj}n4?@Zw!n5jlsUj>M4+qnqs}4_sAR~19q6Vn!jdX}>rwCEWYX3La)hYxX>}rM)U_>"
    "$Bwa)#-#;Uw)oxG^9jx<XmX4GFc^!*b;D>{ys+MCTQf6%_WauXLR(z@6}SUvt89lQ7SDBI?KmjtXLIR+k-"
    "wsyI(P}XWBe(~99v52JJS6Bta&(t*tf%q_ncuM;@+eZEPRMlu9J-ow51&0cR_<@&xUpZGAGtIp#LgO~a;tNXJt6qWbg@sXV-"
    "j;3B+a$)9f<`N3!uXS=fcym`Cgo^lMLbv*uUZ`=cG9#QL!a9B1|&a`>9*c*7A97E)snw7(LW|udt$)rS;u-"
    "zTr+8UXMLx0ax@HOEu6kQU4<g2d-!`uzSreo51X!4+<?v^`g|U9A!$pq9iRGgG$*q>$mtI7yscyMCrGFERf-DP8$b1M=6KcbmuzuI3;bo1St)x"
    "q9L$mYJSe%TOkK?V#L|^iNv@UbLcAHZ(od%OdaX6c`P<~3|2Ic1$Zl<Sa{@#q;;O#0M?=s%x8IF2%_cDGV6XqJg~7En{j+&lSjX!E7~7(cD{36"
    "yZj#UV+>~aO{wyE&P!%v0hw<c&Nd>8m@qkqYT(&R|jiZFmE~H?!^;JhW8<{^|<}?VSi!A(3i?sFDV4}H`R>YQ8>qt)#V+OY#Xf<SNznHUMJW#R"
    "TR49A6SBw{fUw4~Pu~NiqTCu4Q^|mD)f>;)_qIWV8W2D$BW94{+yX%k!g}&%zgcDJvXHO7_Q6&VX8ZvVS?e+ysJ)!mVDpZT7=(}a<(_$Wm7;EO"
    "J9q%No@0d5QqXNu$Zg?ZYV(*-"
    "p+HLi`=XBJ*eY>AzoIZnF0FsBgxJaW?<t#KTGt?r%gu5>3wgMd}AGPC$ilcR}#zDx^3~#^#qfEHYZvEnByrmxlI`bU`XuTiC)%T*70f9&@p|`m"
    "qXZkwi5QG_zifGo;0!{^*s@oSmK5|9`w;OQCmFZNuC|z;$7QN7YM^^rFbvdQ0W`vW0+^9DrLHo%HCc)wWZdA-"
    "J(U#<Tjq{H3sDSB`P(r_sU8NF|7fv4qil1eMcfCXtczwewX_z5vp&5-ma4a_5Te<sZc2eFGkHTVn-"
    "9sc`?p8%rYk0#FR$s;SJZ4!N6*FpGVzp_|ZjWJup2B+|F~_1!Y&%-QmCrvp82by=L?gxV7Iwm{tu$Ly@-"
    ";!*LfRSwHEtNTm8Tc|RGLNsd&UjPFVddB=AT_wM0Gu$WQuNXZ(Vbxw%siLl1C_7QPJ!{(YfV%44VvN?n%7G6*tLZheWUXx>lli1%&imZ2hbh4("
    "b$J{E#nVtQ>_03o5eP@o?hYc||Z=3^vE)Hp_?JL91!A{)$dN!7XM#@WOh`1!a2JvIkHM+**xez&?u1(=F*ecH7sF&Utewj!~E9e2q|1vnf4tT<"
    "~@KS!UPFdhTWyD&rIov=hY+hcY&91&3h%6?%ZrB746Wob8N)6?7BLep;58){Z?yIAovVKhwW!ItywllgZQ8C2CQXngsa~YIYrlvH9f%(^Na38m"
    "`>&YD{t_Agru%_1>2T%aJ>5iMJS2jzohz{uZ#TxFxc7z}tv1$0<644MQonm!qj@(wvduwfRW<0M{#5yZqz=J9HxkmoNfe2+S@dIDT+hyw2qcnY"
    "d<aNd>buA;EFwXs0I?#eFX%zG{^GomQ&!@Mb$KVUg0d2pxiS55*82Z2SBCsZi`!Gzd75SMM=7d6YLQctpJR-vV2G`+QO^xjq*5Y0_DYv#RhNpF"
    "Kr$6{axK?N>vVzv=+wLqi=|OQ4>qD%-"
    "LM{o^DbS%@n0=Ss6wS@RdAA#g1um4MO6#RU4q`jBpTk$P!IxXMRO&hAV{4nFG6JT|jK_dgSyt>DCsCN}(zXk}*~J|h=xQ}~!rrM#>6XMjQ}UD*"
    "5Eq-1DJE3tOFy|HOjquGA2i+rh-zIRn04t)CZh_vciHG|MM_-dtiTn0C7oYiN^n1}IlrTL2@%5oo>!|-^u)>GaTZ*dKS-yuJ-"
    "x}Va_j4A8&%1+|hQ`X3>fGT&jq2AcE8PgXuM2b#7B*jYmyG-"
    "?=V~94(%g<(}3og`zM(}uMePT1vWj6f6l{Ekml(yxW3KcX7)!sqp>4_{HgC&P^sD$Q^dR-OYx2W+X4kw~Gh+LO_pYl)C<dM5MC2rat?=|>5ZU`"
    "z?R{{D%70%v$ko?)10DJD&%R=hB_5_FiMmVm?SVv1#RteNw@Dpz>5QJ;n0|m(QIp%7mGN^9z$xoo6#;6+8_07@ynaLkh5~c3+{36pjbnD>dwZR"
    "!f7w&38v7ee7|MfOvRrquNqp`pCng#RC{H)ikkMg7`(ytqv9$5H1jfl>+-Wxfh1jIxfGdDi-xuJw)1P|cHfMk+Qc{eE5ht|Rn2^`_NPFIAAbr>"
    "F=`Z!ZGzVJC>JB!#CKA&J+VZ&5kOJFkVd|LA~&)c3}CzcNC?QlB9^Hin!6&}cT3}b;|5;h$oVu}ww?bWLVkLu99spUH*>&%g0!HViJX&vmN^|F"
    "Om{kbez*Jgt+CO4PGbCwmrKfHQub{@I{i4U7SNWPmNeol+o<v;WrsLO2C`wpC<V*0wp*dWE)JfU06zRTo$S%MUcypSQ=9+ZTuJueMwyX(=F!6T"
    "h*(<_cKfBou4PF~JuMoj8(X*f#agYnXJNBqEVp?Zha^cwzAkf$b$a65eeXlHP3b3;p58Ess*klf3DZD*ml!`m9VYX@YzW=TwK4!h-"
    "M?=pi}aouhhPCLkCqFSRjd*64!tJhz^-o^w<_I~qjgeO_WJe#pAn`>=LVh-"
    ">HG$vtlgMh20&aL%J)!jZPun&y^Q?m7zbIfrW0N^+=LXwR^Oe{H}Eby|w$TvxzRW?Q@!CVzk^iH1qTuvVMy~oin^+5(k>!(@LoK@>qGcdC>!|S"
    "l55Zlz4Abt=Kst>f(sSkYJ!|NH8W|EoRRnrb}bQuHrc#IELiZ=uf4(s#lA+4z605&q_hi_^waw;`>s9WS^7KH5&tdGv`+=>3s{#Q)ouxswIv-"
    "q0N=9A#}c|Zd}UPs974(=2ugczc66;<YlmBEASM@op^s)X>Zi5oeshIpkF<D~z=0?yegZ=GGVa~1+<Ew6a1i}HbfZoIHP&HDL_NFaM`cho~MF~"
    "UxMh6P1Z;rjdtywbP1CA5rwKl`kFlnz~}e7$0>8aV-Gp5cKsSQxrX{;%Bc{07$NG-=eCkjKP$U-"
    "(D4srJV$V6JcEA%i{FZRP|NCsnj&lh?47%{@-(r&Lp)9a#7p7ih+q?2d4J;Ccvboek6treFDBmw(Fn)vG9^DIOIody7Rz0%~Nfe}8%76iOs|u-"
    ")q=v@{c90M0W!baZbTBgWmMJ@|W907aLImmlf(d1A>SD@qI15;(+>l>}o}>1B9CO0Zf@u+#z)(SzYt(fgEOpyEJr^&tI8dMciy9&@OqrrPUb!~"
    "m+BjetcE+fVK<umACFBB72CvDy)0KmTD~Zt?2FhaYr4sIaS72z9cmZxa8s5?FGkP(>^kGUcPkaR6C(b-cz%e2$2i&mXV~mz!&-"
    "2YLD}8q&Alfa12)xMdIWjcRNh{km~%(*7{EQNMFV(8k$(K#rQ3N8XMSN_d(>jKW3FZ<#iasW=EEF)Ad|V8iMP;mZpg{gCl6n<fw4bHi7RLJ3Oy"
    "Ux&%gs5#aZP&>KnDcoH1Mh~;I^*E+$>!b?4t7A9F*|oikX9c`pr38-"
    "xj?&iSF`Tr*aVM+fiD|a|W=K||Ev`zSL|Gl~I4cDFjeD=gc|r^hvt%z*JmY5b&ohcVU5*&sPGnxqcb)8Ul#bl%u0r3Y^&erYXasqES%yIfSWUq"
    ">&JeQ{HhDRroH|L$?0u*92Ocn+pOx%LZ(!C1c9Nwp9Wk35+fg&TyS2KI!k`LWT8e?W>}awYpV-1zb0;_pug-WKV-Uycw_o3RCPp@o46OG9+$TW"
    "MV|U4icgZ+DWFWK?Bh#dQ3U&9f^Mo50Ds|gFGJ>LvwY$BcZ)L-"
    "Eko0O^7TCc|C)L%felcCq*gHX5z(F?e3%^&|+cT1X6uQNh;pI99$w=2olimC69(m@_Jxesd`w;74qK3STyhpo)y22%yrT*+5pK(a9{<!fo;{UW"
    "k<5f-"
    "ZU|rf^1XLPZQLBLT0G~JYJPnM)UiDtKmj+#K_DFcrrOp*Gt%ZSvTEXjx6Q(^AMvXV0QZnBbX~GA<Dn_kRu@&BTp+LuFb%iIDmbI;Q5Q3OZc6~+"
    "?k;oI-(r96h0`vI{<P{trH9bG&9H_5X=`J7=nCJV`wYW}MH0a;CwmdMNQMR@e-qUvu(-"
    "VDdNkl$h@%iz7MCSbzmUB;un5dEI%%6xW7fiD}mAmsH1<${+{%rFd?%3iHkC*>*Xb}5nGT)UJcHdk@k~uDo9y9^&H08Tl^*v%_yTP0X^{X#v#r"
    "9cplMoLpg^hF(#a@KUm@8OgdQYBPQY0aWgyGssQt*h~O$z2MObWsgTB@@!?g2a`O;NCfnMa~9ZkFI318`(NPXaa$*@Y9Kco*rD-zV`Bc*jltN#"
    "jrSK{MKUi!hI_=w@K7Ns3=0II%seS-"
    "!#+zb{I#ESqd&rt683ld$xf!t^qVfr~r>*7^}Ax33C0j6Sohb|)v4&MvX?PZ&jgY$G4<nE>8z_RS@HEk^BUuxMBM3>DJZ02b&M(nok*pRI@Vfs"
    "UW)VEO`>nq~|r3#=nM_E*wp`5=9S=;_lkkozebYU})X<OmJ1%X(-"
    ";@kAfgN6m7ZkAzy2UGOZrUS#k&W>~GJQ_P$6nLYIEWZz3q7t=|v0sID_Dt6gdp71j6#bm0nR*z512n1!5BD@7poIW;_zYVuI5Zfju(;W<Rl^3{"
    "eR6Q0_-rYLsH8LLMRu60(&Gf3K@fRl`BaPWpxF7xSO!yYEe4qbcp2<o9SP>YKSP729y9y-#(U4*%m#M1<7lge+>&QE~@X_qb?%mL|O&Q)alXG-"
    "@m+5TZBqiIIjUCdt!2pPjf;0HsRHi8=Ikt1VaqF}J&ifb3sQ~5|ALoRW62_~{ZMj(4&qV4gqmzcb2FJA=OU=i5SjipIr66^D&d^+;?+VDm_oT>"
    "wAOs#O+46)ajF&0WQwjrzlf@i=R7xO7Sb@j^=0g&supJNCflA0f2Mo~z)c6!s^@rdr`(~!t;T-{{k(E^mqShB9a~*%;-"
    "!p}H5D}#@23@?acUFOaU(g-"
    "?bHqMD>D`#ZQm$ge=e=Th`d147iMRAjC&U<2?YH5W*eICZSX@T}lt@nDMR@F3$ZWmlt@}U9kM)L+)gZKC_(BEv2DMlCOd!G@WGcb<KKHlz)n3>"
    "3>Mq+e+bH|<CsYTU8GqoAIVVjU0k>C;D~3O&51Ogbx+wAG3pN%sD<pFb#tys_>DJD_htznYq*Gx$HFd6Oqe~FifJHJoNeqj&kvlMH*LhMc)42O"
    "VMZ~vr<eS(mz5QI=g3+&pnY~tCFK=%Y>}T%qc%_Jyccj#?{1-"
    "ya>J`r>`#ZP~`XbuBLY>+oHDDg+kolOfe_E+$<0u^sfv)3}o;lP@7f$DdrkpJRa)KL7R*Z!IH+ER`%@;KMH@N@}Yb`%b{G-"
    "bPW&Z7&m;4Ql$Aq6tFDX6rV$6|LOl{Gz3LTs$^0(wDrtdeo+axc~oIHY(n6Rkt;$!l%!C~i5tu^UUKS{;xYU#Hs2(M4Er|=niN8tGJ=>9Zd1@r"
    "nDtqh{b3TJkYL-lZY(|lHVj)I&!L0Z<l(M4N{h>hBc`|J~X5&skmA3<ZB%SNm=BleAN=@b$lYSkZ!aTPnsM9guPRo~sSgQdJ)8w#(v*WUyi9NV"
    "NfKR)AAW)-SDhq2xVK$#IT@a|zhL6CL<B0OlyM?3K|pB|9WD4?P_`RVK;-"
    "kdf^?dfa{_x4$h;{r#;L4?Kpaav<)+$~9!d4WmjsktpTTDGfc7)B*Fbrf$WQ$^ue9ArMjLMHIBcczbpQCpA}kBOZ+{0vw0S@IJ#db8Ot6T61vY"
    ">1oR3<Lwu$#p|->YF2AyV&89G)Gwm+{JP^o-"
    "F8(WrWGV`OTkD>B)4RH(XrCC#FZEHP>r+QMkwI`8hIBwLyzNgYZ)<lALLbJ7gyJ)?r;nyj{FPv8TCz*rD=28^V*T9WQBdp*JMkbcyibmJNF&1J"
    "h34>?pQDL?tWEvO&>_QsLIN7*EYUOE-p-rYQ?l5Ae_Oy2-"
    "jXtfwIH90cBUx3k}(e$1&bKZ@GxtiJ(J7g;Oa_Ch}DY{RFux|Gu?XqLY;)4rm4e#c=nj{sz<&6lVB#ncAUY{M7T&`tr9^c=~<yA4=ne4RPKHSD"
    "9G0<;{3qrUUWXJ*K^aDjXgQ=-"
    "iB(5_cx!wPZzJL!JdoOp{W?0nf=T<=yrm|OhE6*1*JQw(43x`F<*ZIL~}>;O<keY9U}Q@Y>4A{FL67O=EGycW7AZSA0O7Xy%Qel(qeL0`-"
    "_$e}jjTRN6f=Pj$L61+vOGW5+s*1K<w<h$4tShI7AC5w^kv{A+`c?!+%ahD(ie7K}gzi#=K1(xH$z=;!E;ACH$aioo{pr}Bw3FkSHbQ%3xs4jb"
    "GoHwp0A1g*o_omz8tx$MH=3QK9vjdhVu9bFBO`BxXClZq^j+oVho_)XvZ$Yrct3<1CmpM%+$v4UMpw}f?NX~mBrcRcfj0ad~EZb@wqFQY`S45)"
    "ITQkI}(fG+}L@~#mnar@@4L0b>wr!+2$M24=%mIQ(=SF|}S^J*!^uinLSX)g$>zFI62YncAfy~_Sst;nPBR_nK)|Z@@q(*I09sAQ`C*yjCJ?r^"
    "sk;AFznovmmolxjAcT>9;k{SBuaA?W!qeeLFK<ash4YVcjtFm5ETeVF6G%Y`Cg!I`%uU|xOg`#vbn2BU(y<!%+J@BGgKhx&+&9>p#+-"
    "~y*(9B=EF?^DO*oT-phR|z`$AQBYB}m*kzZ*8g6(z49Ixd^22(9Lm*)u(FF%jWvlFi4SVO?#z{vM`a`9#R((;<u)oFu18yL_PrzCzLq^uDysCS"
    "_WdL#AG^Oh$PfKXRRaE~a1?X%1?O`#RMWUr9vhO1l2UpCcH*ZeKRAJf3D;PM#QvvyACYOqhmO(DyMF3a9vVGK9vtrOXupvMY8-"
    "{=xFnjv4*3txzYT%<69C--_`#zeKiE$%wCwA$ha@^et-"
    "t;W|ZAoz`3|VKse+S!?M^Krjc~l)H=ZtQo1IZi7${TT5)t)G@t&F)RP{tx8&Id?}jP1-"
    "w>Lyn0lJZiN;JYm0XnJnC4FlqcVWdGg#b%>CCYExlrQw;C&}c9N_oKSjU%F(>$9o<1y*1MXMP6?4<E%VTROVcVu;NC0}3Xk@?m3aY*-"
    "yE(7;h?>&2VM7-c+<c`2H&;aq)NVFUFAli{#j*mzy4(+UBY9G?V;f^R-a7^yW-VV;`K{jlry&4_JzMEoPIIG=KN6)GZub`QHXbh2m0D}iY!T9O"
    "q~vEYn$Ce3?GQ!~R-qZl)wl8Yzld6jh&_ju0AC}D`k-"
    "+f@F4rzrEUNFbqYH6>X~1rJx!?6uugUv!d2;QCJC{Rh2nqFD?>~W8kk`Z`%rSy$(kr1xY7OnN5?r!r}(CvpF}#iM@((j!#bjWcyMOY={a;hf#n"
    "=7t)l~<wcSDN{kVF)#2H@9mA3W@2W+r^TG}jM>QCjaZT8E&|1{FtMdO3u;dSCmc=_Ht05a+G*fEii&V^InzN{QA$FkI9WZ%&q&gb$grPT`Pb6Y"
    "mPYpt3i5B@A*%`03~|L`JyJ8M67YX1OJ$`1!+XdZV3-"
    "0z*u$xB)zVSkzD%$XVD$YET4$Q;tS?W<aaBh!NddSEs<RPVz@I)6C$$N&@r%9vrxI$G(m)8VGn{+6JM@U4QpSU1)8GxV<FXEm)+&T2ZP8b%)D$"
    "`x<icAh2JVxEM=67bxRElJP3PEk1(55<@V?SFE(vBpt)+fW_KwAb4O2RN!~gfzp^EUA*a`*d_D!nfVoKI|0Koz(+(Cs&z*uydGvUyMjdbbR_*U"
    "XxKDdIxoTv{<3;Oh(v)&QUWZ4e`425q%>}FQGRCfxK&^bz$qw16Y*bJ5of=f^b?oetm$P?t6DWxu!1mSTw3BUiW7*ey0z|g)@K<E5dY^Esn{j$"
    "UJT-X{5@(Ks>M%*)9v-R1ZEdob|PkeQLrWQ!DxC40W=L*Z8$@-4Cio#!d;U-"
    "E>E}=z_*wS#}*=Q!lXiT0)ug*c`4!8=6qJ6+pD$uhHyC$^eRu9^o3EqL8ANZQB+jRhn!?*eMtKkz(Ea*h%NzzpLUZ!?2MwJG6Y4%n3Nh-"
    "<A9a)?q8p%0Gh(!xU@qziLxAp83go+v|N6RudEQ<v+z?`D^Z~o)1xBj5u5a%P21*TzOEu43)5~h^>##xrmYmn!N4SI#lt7vi?_EKtQ0UKJzSJi"
    "Q%pq%b}Fbv4^4zXj|oywMsjnpm5S~czoY2F`j^lI8&Jw-Q3zn+4fQzc;0($8b9WBv4jQgz&`#F1)TF^qSf$5yaB84E{S~K=_`j-"
    "#yKSJKk&ewFOQep{iDkhLsbr5>{AjYuzeoW#w`VM=_*Ae=z;rvQ`ZdJ^m1r=;Dsr#$={<m=hm;<9ra_kBKB4MXDh)UbPAjM{)g)dF<V)Fk2xA+"
    "GdgRkxXKEm!#C=;+><A~Ixf!IKl`ETV+^C)xJce5v~o(XMWir{VS9u<TVy|573`*nil%%0@$)OE>H$D3d%8kw(Yt*CA!@chD|q$L26BxO$+LA^"
    "<)l2RpSpt0rM*46d#(AYMDwA8DFA_VM~5=De}G&F!(MzuZ>RZVxjs8fTJqZVrHH&{Q0mpe%h*Iq*-"
    "iL^(^F<R^%We&Opq?0qKVsRjvT}mOO5%@3!XJW6Gu#{y4f`1oEjN^(IMqK4bb{KSRV(59s<4fH3Fg-"
    "dg}VEtEFAui@rY^BF=0P4M=%A4Sz>#W^1Bg=H!p#AW$Tt$V<^Jzo?T#-c$Y}8Ch9P`}u>g_!u%g?JEu$Dz01f00@=8=xV7SLT5~-O4t7ZPKZjM"
)

G8 = 8
NB = ((1, 0), (-1, 0), (0, 1), (0, -1))
SYMS = ((1, 0, 0, 1), (-1, 0, 0, 1), (1, 0, 0, -1), (-1, 0, 0, -1),
        (0, 1, 1, 0), (0, -1, 1, 0), (0, 1, -1, 0), (0, -1, -1, 0))
ROW0 = np.uint64(0xFF)
COL0 = np.uint64(0x0101010101010101)


def keys_of(sites, masks):
    """Canonical uint64 key of the subset `mask` of `sites`, for every mask (vectorized)."""
    best = None
    for s in SYMS:
        img = [(s[0] * p[0] + s[1] * p[1], s[2] * p[0] + s[3] * p[1]) for p in sites]
        r0 = min(p[0] for p in img)
        c0 = min(p[1] for p in img)
        assert max(p[0] for p in img) - r0 < G8 and max(p[1] for p in img) - c0 < G8
        T = np.zeros(len(masks), dtype=np.uint64)
        for k, p in enumerate(img):
            bit = np.uint64((p[0] - r0) * G8 + (p[1] - c0))
            T |= ((masks >> np.uint64(k)) & np.uint64(1)) << bit
        for _ in range(G8 - 1):
            z = ((T & ROW0) == 0) & (T != 0)
            if not z.any():
                break
            T = np.where(z, T >> np.uint64(8), T)
        for _ in range(G8 - 1):
            z = ((T & COL0) == 0) & (T != 0)
            if not z.any():
                break
            T = np.where(z, T >> np.uint64(1), T)
        best = T if best is None else np.minimum(best, T)
    return best


def popcount(a):
    a = a.copy()
    c = np.zeros(len(a), dtype=np.int64)
    while True:
        nz = a != 0
        if not nz.any():
            return c
        c += (a & np.uint64(1)).astype(np.int64)
        a >>= np.uint64(1)


def decode(blob):
    txt = zlib.decompress(base64.b85decode(blob.encode('ascii'))).decode('ascii')
    return [int(v) for v in txt.split()]


def main():
    n = len(S)
    Sset = set(S)
    boundary = sorted(set((x[0] + d[0], x[1] + d[1]) for x in S for d in NB) - Sset)
    masks = np.arange(1 << n, dtype=np.uint64)
    kS = keys_of(S, masks)
    kY = {y: keys_of(S + [y], masks | np.uint64(1 << n)) for y in boundary}
    allk = np.unique(np.concatenate([kS] + [kY[y] for y in boundary]))
    assert allk[0] == 0 and allk[1] == 1, 'class keys malformed'
    ncls = len(allk)
    size = popcount(allk)
    clsS = np.searchsorted(allk, kS).astype(np.int64)
    clsY = {y: np.searchsorted(allk, kY[y]).astype(np.int64) for y in boundary}

    # decode the integer multipliers: F_DATA is (mask delta, coefficient) pairs;
    # G_DATA is groups (window, T mask, count, then count * (A delta, coefficient)).
    fl = decode(''.join(F_DATA))
    f_pairs = []
    prev = 0
    assert len(fl) % 2 == 0
    for i in range(0, len(fl), 2):
        prev += fl[i]
        f_pairs.append((prev, fl[i + 1]))
    gl = decode(''.join(G_DATA))
    g_rows = []
    i = 0
    while i < len(gl):
        w = gl[i]
        tm = gl[i + 1]
        cnt = gl[i + 2]
        i += 3
        prev = 0
        for _ in range(cnt):
            prev += gl[i]
            aval = gl[i + 1]
            i += 2
            g_rows.append((w, tm, prev, aval))
    assert i == len(gl)
    assert all(a > 0 for (_, _, _, a) in g_rows), 'g multipliers must be positive'

    idx = {p: j for j, p in enumerate(S)}
    s = [0] * ncls

    # (H) rows: Q * sum_x (u[B-x] - u[B]) + P * sum_x sum_{y~x, y not in B} (u[B+y] - u[B])
    for Bmask, fB in f_pairs:
        if fB == 0:
            continue
        for xi in range(n):
            if not ((Bmask >> xi) & 1):
                continue
            x = S[xi]
            s[clsS[Bmask ^ (1 << xi)]] += Q * fB
            s[clsS[Bmask]] -= Q * fB
            for d in NB:
                y = (x[0] + d[0], x[1] + d[1])
                if y in idx:
                    yi = idx[y]
                    if not ((Bmask >> yi) & 1):
                        s[clsS[Bmask | (1 << yi)]] += P * fB
                        s[clsS[Bmask]] -= P * fB
                else:
                    s[clsY[y][Bmask]] += P * fB
                    s[clsS[Bmask]] -= P * fB

    # (G) rows: g_{A,T} = sum_{R subset T} (-1)^(|R|+1) u[A+R]
    N = n + 1
    for (w, tm, A, aval) in g_rows:
        y = EXTRA[w]
        Tbits = [b for b in range(N) if (tm >> b) & 1]
        k = len(Tbits)
        for R in range(1 << k):
            m = A
            for q, b in enumerate(Tbits):
                if (R >> q) & 1:
                    m |= (1 << b)
            sgn = 1 if bin(R).count('1') % 2 == 1 else -1
            c = clsS[m] if m < (1 << n) else clsY[y][m - (1 << n)]
            s[c] += sgn * aval

    gamma = s[1]
    for c in range(2, ncls):
        if s[c] > 0:
            gamma += s[c] * int(size[c])
    npos = sum(1 for c in range(2, ncls) if s[c] > 0)
    g = 0
    for v in (P, Q):
        g = math.gcd(g, v)
    print('classes %d, equations %d, g rows %d, f rows %d' % (ncls, len(f_pairs), len(g_rows), sum(1 for _, v in f_pairs if v)))
    print('Gamma = %d, s_one = %d, classes with s_c > 0: %d' % (gamma, s[1], npos))
    if gamma >= 0:
        print('CHECK FAILED: Gamma is not negative')
        sys.exit(1)
    print('{"interval": ["%d/%d", "2"]}' % (P // g, Q // g))


if __name__ == '__main__':
    main()
