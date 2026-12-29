"""Exact optimal forward sampling certificate at (w, k) = (3, 19) for DNA and all ordered alphabets.

Python 3.10+ standard library only. Run with assertions enabled (`python3 -I run.py`).
"""
import base64
from fractions import Fraction
import hashlib
import itertools
import json
import lzma
from math import comb

if not __debug__:
    raise SystemExit("assertions must be enabled (do not pass -O)")

W = 3
K = 19
N = W + K          # 22
ELL = N - 1        # 21
H_HALF = N // 2    # 11
N_WIN = 1 << ELL   # 2,097,152
MID_10 = 1 << (H_HALF - 1)  # 1,024

ALT_A = (N_WIN - 1) // 3       # 699,050   = 010101010101010101010_2
ALT_B = 2 * ALT_A + 1          # 1,398,101 = 101010101010101010101_2
FOLLOW_U = ALT_B - 1           # 1,398,100 = 101010101010101010100_2
SPECIAL_WIN = frozenset((ALT_A, ALT_B, FOLLOW_U))

PRIMARY_SHA256 = "9b5854f3b510a71cbf15f8e24e417839d49712f5912bdcc0dcc880db9babac8f"
B10_SHA256 = "9f0cf7cb658f4006b95bc0225d7eb67b9efe9a2725a53e0286bb0980a93ac656"

PRIMARY_XZ_B85 = (
    "{Wp48S^xk9=GL@E0stWa8~^|S5YJf5_IIG~{#^h70G{^FA#@{pfJ^o~gKD}&F2UG%nwx<mHzLMr>_+o(6DHeZ?-D>n>!Wx%#X>?g"
    "twKtsKnF9I;~3rT;E<Uc=z-OUDUFv7&DV`irQQCY37i1*pCJGMo4yB1E0c}@48s_5cw*^R5ApBxQ(Dm+NFSsRBs_IbWz^hbVP6Zf"
    "zz(u@%)_koB|Sj!nhFhSD#Gns#a*g3F%@4tuZNQ?AM@dAHJav5V6$ZOCQPZXYr)(qf<+xlg~i$4PX<};Ae`R#4p9#I89RQvne$5S"
    "eI;j<0O5__QJ7Ct2sql%Vq?iB)#Y;5aZR}`;=$XYO1t@pi5qRmsWYVB-I6pBb5QFet}KqYaOO=}CVBWs{p_IyzOY&O4o?D<Z9QM@"
    "DAmEo4`o=2FR6XCanoJ&0ZC4V!sal?PeAwMCf*8~J8P=$ZJTOTBogm#`wm(os;;ZQRfgp>OhD$|2FmN;NGX<q`Q~bMQUzb+VPb}9"
    "J#Qc5=i;xV0jiO~$jk}TdehnmhsL$Lp$`GIg_)U7qOX|cTs=vw^$SDky2pAg1C$ovEMggrVOXv>ieAIgSkmp?0xWLp2Oog0V^>7`"
    "qV3fgzTeP~BHoux8cTWq^F>$d%L26zuPaYfkY!KPXOf-|N_G#I@rw)}W|msPK+P?AIg4D!I2$FGG(PRK?!TW%;^ke-4Lke$#rve<"
    "(>C^02Z)hIQV}&x9nDCBPB*c>F!UaF7a|);YhK)|VjDsJfo-4o-v>@C%<SM={SICcThz|)J$~s>k@CHsHQ1_pQk|(c+nDZhgl>JQ"
    "g}H2P$NxG5<jBM0%$5}X^G3nT;-wK6!MgGK;?Y}SP_hwEaI$*n`e0h~qf*t+-xIi>GDIY`VY2QqW-qFY{bNdn7o&K0@>hT8zrOup"
    "s7&&!b8+Ol=52%6i0U^P;Uu%m+6?{S2I%V=KZl&dqnDbOw|<oG#|oGF(-jI+z)ST_<sg$I6EgX-xfdU9W!sh1)NdVss7GE$>~3B^"
    "$Cw5I_+}y+<)B>fa<z#=@e_|O?PE2Z*}d;aZ?$RWJas1fRPxI$w8zlbiNb|ab_t-X$@i9tosR2nsb)t$2XtdE;ES*V+u{2Dt7lG{"
    "JQ!X*1Y|`jFd>ML3xAdncXQK0&I<CVR3;ZC8E@BmdgxJac-w>`Z*$i76*xJNtw4v|<<j10?od|5LzG`cn$%IaV4xYo$gq0^lU<rD"
    "WW3z*4r&w`wW6O(5;K$+%|Mio$cXQjhG&_dimjMWmlvKKo;le73RzLnS)|Qx4n<7*ED0~RDc}$+f!Zq@P#+$$v+i%L1=OyGHMrr="
    "G<ohNU%OscN&$q-BU;(s+KK=#3?za$C_3D+D>P$X<ov}MJ$A{+nt;wU5*xA3+3_4pU6{<&c6!zY?ZYoD$KhBfw@3B1N`v1rub_cm"
    "`Xs~L>6ymo^d-<EJR#h7$ZmJ!()Eqz5KSu-zF&>BX3Gy`Q~i3_i8hmBV{Fp426!-~p)CbaYQ3<3eJdTsXPi7h4@bDj@26E;X2aqU"
    "VPw|Z9TX|EOm5C=NVZ%JM8??K252WUCG)rAAX!mETJOaxP7_kd@#Gxm)d^!uty*2x$~Abg1qC<1vz06G(9a*0FJ@C8cm{oxnWutR"
    "4suz~h=mT#M`?|99=QJS;DE2$;X+C5qzY-7SQ^}@;iy!*#L_N^q8RP9md+si3hL8@$dS;i&&;4JjP;ofSfrf~-2f5huInlK!Wk>u"
    "9i5yt<yer{!}>Ev6`3lhl`<6y=j7*{lka|Ts8&Ykgj{dE-~?my!YWZY>+N!0PLfT?bWG=Js3VUbm#7z>bw=Tr*mTkpxEdIMrjdDI"
    "{))YznAXM-H($kfzF~dCd2YdqE#Vh}v=yRH?T}hZSZ&qyygvA*O0NCtfOigGNjO~K*21$pO334x#q)cK4HKBey5at!=i>NMXIDbE"
    "L62jw<}>>K#3y)gMWLG{k>B32pZGR%bXkK4Nq?UQi<KTN#TJb*EfvpBSLi=qLT;Z`6KW#6?KXM;l@Clfew_osSQRJ>v`E$4%OFQS"
    "%r2Ox@Rb|IVgW@Hhe8~D5@b|SZEP^urT^EX>T$C7BVmpNV=woSnK<s98#K%4MTs~pdD<J@)VGQbb90hO7MaV>5an|GI(IfCn?>)B"
    "DG}W{TNA(InI#L@ms3PgcMVgs0~MCx05%LOSy}{(-n@tRWd@i%X|(mpo(Xa0fI>fn6?PRkCY0yw812>l)B$_J-s_4-ax&xOt(Jf1"
    ";>(YwQMa~%0oT`O3$m&&9X|tM7H;YtT!7n|{AW2Y#L?qUfceZ@J5<d1IE80JUY-aIcYwz-mc<83m#`^Dk;OE6+V3?^GU0g`?8ce1"
    "+dN%s+gjQ7DGv|;_Aq&BMH*rABb~tgqIx>xUg5Vz!ZY0SaGsP>I^)hNk*!NLKg9YU*BX8(Yu5PYBFIQ|MK}vG^ZfYJvu8lIXDzn+"
    "ms^-Jk&_Yk6Sxd~KdzZVzLF#|d1%IX(+h!s>Q|AE2jf94NFW97*h&7r6j`#TxX1vs!@H4?d)+yIdK^o8cEXYjbygX!@{4abuBJoo"
    "-_Dp|&d@k9tR)bU46MRc9tRIDG8_rH3L@O+dN8{;4VhFd&Lx!9Lxj%`dS*cmb39xMRBD;uVd|9`vZytt*4hn|{uO_~J`mTB@L`gW"
    "zQGlsHTbC~diU`{vT)Rz166PV$CL}<R7F^`|1&T2F*)3xM;-T))k3q7rX*YAi&fV8uI-olnb(<A-$cW<*AHWH1qe-o=6>fz*ClzV"
    "m?Acz!H22Tx{PAw^zJ8Ui3UbP@lf_AA%0KoXi8u4({3zeWZ)!2N;X-ER(;N7&M1Z#B^I_m%&S=NuC|rs@k4kzy%CVd*R7aJ<i4*n"
    "P3gja2Cn#8Q?-IL3avg?iuO^vxR2mqrQtShw6`7@lMoC}n_pl<U9<5aQogpBw_w=60ywpl$0nYFZBoLij+<Rd>YKLPb-zRcrNR7F"
    "0zS+kRQbVsogN`_5?$=If!UlJ_nujvzo+`EzV#E|)rCca)(%syrpt08!m|I1zpeIQ%2y&C<V^Hcpq_8xfLteny4~OePVhC<e|yX$"
    "B0;TH?b1kBxe!Vmg;x7k4yFnROS(DV6gd%pgH*ER=G{)vt9mt-*+4k}ezj)P+;eM2r;+T$8#j^9+l&StHJqj95jB!Q55JGA)5em>"
    "J3DS;soVlCfeZX@r|yPp9qbfU-W;Q4_2yu4wug+Tvt70ca_D+U-tVsummb+d!jWSr3+jk~g0-wpV(G|bNAH$$1H^dD5<7?l$Jnmq"
    "Q{%3es#@KP1>}NaSb+nD7Ns(%r|y{<`P9qJfx{=u$nz_N1H8=xro|{oehzd9x%VU)Tpyy=LU_}Hi^aVa-In2Cj040yJ?#vB;8p0+"
    "(9g9zD7%~%nKxt#IonUZd}CG2#?<|hU!&)~gvd8R$AbM@DY-9AOw*8D80Poow;ml+X#ggX<g__jtD{3Z-@gG|fN-9(()NX#+bGa2"
    "j{d@Om5)Nk@zk!qw>16eN-U}sVlKi$r4?9453JYjOBifz4M3zaN&m8a^jUxrVa1Wlh;lKX;bIN52$<q$XX|H6vLZ@{zzxwFCezz$"
    "Tg0M1I;uv&%Z`pnTBWX9Fy%?BCE5vO;+2B_H7)oNpBr5U1i0DBH^tcb7A8kQHxg>uy9$||kHoQ^FB04yJnud2DtJem@6XmC!`?)i"
    "0#qrWP#{TP{-O*51w%&qqO(t`1B$=N!7%C8y1YAGViN_9VLP80QdoU{a%fplru<&axUx_{D=ZItCQ)VgVFRO2Zogz-E+y$-bvmbT"
    "oj&0Itae)wVn0i_M<CfybgF_H4TKoaQ{GCDn5$m!?$as%5Hdnm?etaK&MH5vYC9(N?2(S3zE=yCr<QzZN8R3cpxwn`MBusS{<PjZ"
    "+*Z>xj&6-q{N>Y~t(lZDwyk-7_`+Y5#;wItQH%6U&r7z(N$I4x08Klp;i!?nH6=jpIzssM-C9Nhxvk~YBeXw+z!}S${ji+nfUyt_"
    "Vdoi$3|7>gVK~Zch3gyb&Wyl>(OjQ}FnP1C>w~q$2s;6eH_K~lywG%_Z4UhCR|S|a)d<3M5SEHSn#XxpdP||RiX^Iz_OI`R?#h-W"
    "OY)R8%7evyC41*x8~bkqPe0>w9hr01@Om8v-Z0~Z=9-YT<n}E&T<onmDED3S_qzhBU4z(8`aX!R5tcdBDL!F6aM~Bv_W~0Of{S0}"
    "oNm6rv&0avbwCm6zoHK>RL99tLW@|3(}+Gxzc?43eP;l%iU7QHgKk0~aXn*ADi9KIb2qvOpeS}ro8Bs^`9bEye7OqL-^oQ$r9h+z"
    "Q6FFIi)82=oGvdqEp4V{t52$l7OuH3hmX{EvpXvyv>B^cz$NhgcIFd{p#EBnlNV<kVJ+PUb`)z;A#aaC;Rd%4$cn3pSOFFJ3FuTA"
    "+%{4!+?F!F#ouA%0%uSDn(Bb{rS_ty=%E}f9<nc3JERC=H`@yC>~;zL4T5?td(UIxW|(Bms($bTT<Ocrnp@VKq@7P>!H<X$+{R7P"
    "1snC~5hP{<Cx3d;Tq<Jhn54*tJi{+g)8D5LiNwbw`JZ$vR5HypMxtHZ-01%!f@*Hs`oazKF?{az<HpqFE!kSI+yjxV;<yGuj+m0?"
    "E3yn8G4phH6?89ejx2IYRJ)U=dr321zH*5gSx9Q>frN6(UCb^}mdF*`v~f`qmkT?X1<{*eivR<v{YhRp1w14GhKrOuiFP11ZXY=4"
    "9S*8l8B2>^rhS6t(Sd&PHzj~hL%x>>_(2LX7GB5Ky9|q$@`&3TIhoMInoxe;45R3Qe3~K^Ej9>%CNHt=^Pb~LXIPknX7@&h^}GXk"
    "s9q06f_op%%4QU{KaM6VUDe>IMw=|kzFR(EDbuA%-915{D!*IOGcg-HERD&ppV&}QV;yDR>-_x?Be6!nyX7cW`Ub5-nO8OgvDIV!"
    "LT&l^6IPgKr5LR@&u((%N+R}seY#g6cMxU3#q-~r-vW82yq0r%oP?87zC-??s)a%-*k#(%M_l=^R0zC%_nJwTa*D8Cp@Na)x^-_%"
    "5?)@>o!&Jng7-TkUsvcTlNdl`Etsa9o$#Ka@TO=mN`S<{RQ?b!;0z8hgQFPnX7jb<m@$9M2#oW=)O%-^{(<~=yND-ye;L1{;MJz`"
    "i@!{arIZib;UHj3Me{;3H97A23oO2GLQ;CZV9`zS<l{_UGIX^&qY6@&n55v+cyMj-Elxkfu|Ot7Y9%jjDc^jJAOfOz5@2!N5eUxg"
    "o)vOKj@$>F4F8G#rx(MkYMp)6sPP;>kDD5Jup3cjsGlAtxOM~l#~CBgMJ6>zYD}D!FOxspmXy`uy?YC{pmaS&R3x|3N|#Q%Y}cwC"
    "YQ2I`lnadV1>c0PacK-5t(DzVL1dA)*+_JhIySRXf16f3oD<}-4TKlB3wv}m<dxUep#AK@vq?Kqu|tQ9^)tl$)E8rc6hm>%K3?@!"
    "1nZz1SuI442igtYXaty3s4AlKN4t0~&$KYV^fvVtZa0R~Ok85-qxd3Q`!C4Vu1I&;z$T8*SUy!Z-yp}XWT70WyApd~355d0)yloE"
    "zD-9TtX>_q0zSF8Mr5KqF2q1`55DdVv<Wfv55DK|=!v}uS#6-|<jX#ky%&sfnp?y35M)jzk*1Qm7KlaU^>rV7nLx+cj^tHG2>s0g"
    "nkg&5BAu<vpI{00h$(3TvZYfoF^eT}X={E8XxJ>C$10JMc-A2vvmtWsTb%HRJCM0>+uIm{b_hfT^x3!u^{Y2mW!k6iBIh4!($*-9"
    "dK+R}1_GVQxWgxM8ZRJ|K)#d4_gCtB%jHqmiOx*&ocml42yWdgz7jT<``cl7d#_`g$H}T5yL4B+CVKA5tzzD!^A)e46l(8>OXhj8"
    "%<2~le{%*)Ho}Qw3`!G$dYjRTBYBY`gks})h*U7j`|998`a_Ywh05w+7@5dT7FJndlUlXwS2&$s?l~vogZP35S{(QqVXV1i)G%v>"
    "77{FXdINL$hBKEPH9rd{=V1_zCJS;mUdyJQa<B@H|4Xpwt4iW!{K!tMt=*JO<`E1P9m6d0d2<_FUn4!4c~HJ4w&o#pCqBs}43*bf"
    "z_ESOgAG7@838_Df)NtddRflDlq%L`0%=Z*;uHmn@g};XWXY3h(qwj(s;s{+QeeM+lHHoB_R|(kMgqe52y!VTV{{jyO7-nil4uLZ"
    "jN>Ldf5u$cXvz2k@hNa8PR6H)@y)}?LHVK_#1^0<ZWWY6#*i3R;|=6M@w?!jUJ-mtlZ5qTnRo+6ZU@z8X82pm=q^3xI3g@anoc1V"
    "#a%jW%}+k!*i=wJ8$vwXWVwEz`J&q<yK(UOgGcm_qNbk9MKN2NrnxmO0ieIumJWHZ!{o6_GlC71sMT`o^Qj7)g5n(1K{ZgZi%?{a"
    "%p;yYq#e;ypc|I26La>8Dj6M_F{TNYH^bl*jHi-6fxySume{2qXWO;^0KPr$93du3zdcdh3sMHCP2U27v0&4r4}v&vA#1u$CpYs0"
    "ni{}I#mrsHCQ0W(s%<E9677)xIeY3#lMl#isLeXwj=+?x2)RO9kOJ%aKX%5I#SDCs?m&3*X7Va(<7{twRXDn&2DOhj;goF5Yv6?6"
    "B<%`6RAnIuNSVGTEVFT%Yk5;`zUyqdsIDR?jq7t_K}WPMa?gD|Lynb!%MnO}qJC5(%JWhFAv%Gy4oG{GHqZlXmp(i_)7^@CB0JKc"
    "Ac}{b%$KlPoVKb88NBtlD7aRz^l4R}j&pAU;^T4hW;<O4{ta8!EzT})@>}rjzPBS1`qZ`+JLm)6ob)5i)Akx0XTe9+GU2BP=5Tr;"
    "i%k^}C3=Lt075Gh4m2of0?e<_EVxAd*o{EYc#wd-gM-9;tyR$%5MPWWQ*qf2_*U_K$(Si91<K9$+zh!*S%}n1l||K+$2C8FVH>IJ"
    "=6oLLqjhPd-W<39?UejR6z=6;)7~&a{L%xj+45^3Ob1V0c{UG1-hup9<f0rLM6htVEoc8au@t~qvK4+tRCg}JhO3C0x%hYdzJn7_"
    "qoV^2ND>c}?-xfBbu<$FQ45_f7m@0ukaI;aZ}UJWPPKsWZ+q~KF$YM^QT>$%yB(F|cmn+W2gXT-Jt?}GDaLeJJ6m0))p35Qd(Dx7"
    "S2o$0$~{gg8h<SR3*H@YgKPuhEBb}sn;8c7ZSW2R$z;H1jZIuY-XaLWF@pYCx2VnZg0lf_1yQ7VIPN%tQ+&-#qr*dzZrX1kP3|eZ"
    "Qy6&nWUH9vu4cWJywWAxuDZge5ACK5bO6$|e*V;CCeH-W48Ns(jYpD7dma`hOceH=L%Jn6m}Q4%tF~uVgW1eIYhi0Zvu{j{<NFc1"
    ";k(e<XvJ~42|}}imK$7i2yTm$Kxpnhs}<IwDYnd$f!(cGylqixA3MW(oPe3W9|t|vH0PtM-ijU?gqx$fQ6<kdP6j0gtL5Us3lG|P"
    "J&0(L+K(x-G^PTd?R*?|e|9G4F2JWrV#Z22ofjOz{Hh9Yu)kn{?I{r5f0Sh%9CN>TqG8$s+}JZUbUTd59%ft1a9O9Ws_*`=czN=;"
    "0WhB;hlZ@kN>aGu6Ky3_gK+5i39`!zBWk=k_afid+!dnWaBN0#b0L<*LG1>|0-B5;9CL`(S!uAeBhaA|!HOb(>SidiXX!mt_`ytk"
    "wq7w}cVP_?t;UyV3U(aKudVIdBSr(v*+tpbh5&tPCmp%iKF2H>qD9grpU6Mpby9BjxUIYiTopz4ojC~&nis|wq5TtY7xD5WonLK@"
    "Z80U8y7^b1##*hJ0#w;`Ne9Bfc@YLJJ{xq#_0+e|bCq(v%!LKv1&v{*;HI($p6bu4UcJ!K&&u!B#ew-uxDpJmPJ~KevRho)E{=bC"
    "N&QPf!j#a3sGXR!*f{e2MeWPg4rdQy3Bu$e@W-(-v~y`{wC6&>I##uys?Kl?5o}lgTc2cNfIeL;4^OOp8Ysl*_583Bcdpvoq5dbl"
    "bGym5(-ZDcbdqRDVf?IJY20qp(G*Q0i<x<KBFW4p01w8Au`*x$DRgr1tdX~tIpHywL-Tb-)}7MSZA7HnZPTQgy_-RZ5@4>!6d0>r"
    "TaSs_t-(LpC~l8&|3;s9X6IjwOUNqn2lRN*xxo!S|E0JOf#FDZt3|6EZ}m$AW?pL&>*q9ck%Ft4Bi1SqD>@eB$52gQaH#Mw!ZT=H"
    "9U?i!Z`#H_(c*@zS2&*>7Ve(^x(H3bAxDkFMs*wj-UMdJO`AKYEV><(2c3Txb~BNEJHXh7K~Ue@0F+}b;LSI*C(8;3e484pR4fbW"
    "hpImd^I%1WJKcECX0FPD`4K2IuLphVj(z=f**n$f2gGzscka&@E1h5#gcxeQ`$C{yQ3E{VPawPJw;43DnSB<u7cJ}ES=#Fl2%p*V"
    "3bEPiW<PF6VB30sqGca{z)dLeV$4l$9=^f*$oO}N0|$u@=c)0>X)V43S^GOUW_awc(x2O7mE15S7onpoD0GkE{gZf~YLHeu4QJ7Q"
    "X(8H+tkxoodqPt;3MlN_rqzMNOH(Lz6`bDLOZrVtYn<U|JIL6ZoHDz67OqBuaPLZ6UU2TLMg(yQIk7alQj=zIxuJ~rmnU>u^mQeJ"
    "^iJM>Lk0EMl_N=uBX`DPp{y}*Yb?_tRzRbUt0cCUZ(RgGuEzg!r@iWQB+Y%wAVK89$rAb*)N)6{u?WB|*cIlpSx<C!(dOx6Yzihd"
    "W`274%CAbrYR|}}uvr$aXEvUZHdcCs7t2gTm5(}amy^)zs;f_M2jJg^gqz%EyNzvT5Z9wK;DrHR1|I2!)!72cbNcOkc$4>%uI<?H"
    "T^7tx2)7HuvauJ87jEt-NblE5y5GVv^SoCkt~&;k_%ZRYjkN&vDk=!5`v`hf@l^l>#yHy1m54<0D6zafh_`;o%hua5)55zpVffTe"
    "Th9r%rjuj@vLGsdAN`A=K+v?P)RdEs?Sf#I0Ja4Q*(kq$?^$)V7ZlaMu5i;gXo^nV0Ax(~zwEmjYN1xyv9c^+6g5OpZG%76^HI9W"
    "(y$?d47!j;w%KilzU=UtBA?xOz|o`yH85341OB?Z#x^_g=BeOALXe+nvfkWO*hrFjCJ)9LnM@t7x^+>^RTib&eg%8TAKb*rR2e1V"
    "KO(vP)>r)k>kx+SJ~Y;OopPo_f}0ryztwnRQ{E}%9?)cRa4;fv87-g=Kh7_sfc$S*5mA*Nj4?H?5O(p9Pu;epUraWFfSD<8b}cJ~"
    "xD*6g+dByMB?`%N;v7Wj>b8qw$OTs=4<NNA91DXENG|}iLko<cA#xHLAyj&8O)gt_4<xa4u(!D#>sS&LD51#A&sOat1pkx1%nO$m"
    "UtK8TD$?!ZfpyJ>M}K94!`T%lb25bLVMnLG6WxzkC3mgBy^MNol*)_1CV-ov-qNs+dcoa&DRnt~3}mTC(3=Q(z?`RM%|vl-pi#4_"
    "#&V%m%@93sg;jLP$xw^&*qX<p<X*(AoH_lQhfR9^H@`9B57wgRb$zUicYau^WW{m*r4Vx5Fb{@vl<c~DA<z4cq_IUzt>B(iRkq38"
    "pB1@hJ9$|X{5We%QeeKY(NQnxPC{Hl&XuN5<@=V#rY!pNYe4eCq9oiKKSV1amLvk~P16)E2fN+5-t&NrZ#iM6QRZ8FeJlG|*jz6U"
    "X~@Y$YRy(w`g*(V<muM7fLC;G=smz=UZD^bFVM{lf1w-ejlb<Y4->%C*=eYx_Z;~qa0A<P{DXp!?E>3hEzs{r>e6uDhCq{}FbdaY"
    "-8VC9ZH+h$!?$A#Q$bbS3NT60dw|k@$CC{SU{tHzq~F2!W>p>}_Dv7Mk@b28|KVvq1Se9?sh0ScSfP%1exZK0?C~Dv?VwvK%EN%h"
    "#<?XyeHqj7A#!N(Q)>`Rd5jzvsfiRJ@xJclxpJj0)V$=7Ps|)~{2L$k5y?iy+V>*nk8~G3V#QwVQq|o=O7o3Dh0yvn)Qu6V(hDmF"
    "o8o;-ciHr_)+=>(glPbWNr-w&gOt=s<g{`9_UtD!?0iPn`IS+@dLmG*>oC|QY$fAvau&*x@0cDhdsn>qH^>J4sz+l8-w^9Q&sh}|"
    "^wk$8I7Ap*C1TgR2hQJS8O{_kWUlA(+oqph2*b{mZc&%<%gz1Uo~}kKohjIEFv^s;*qX@~?1Z&-^nNrQWj;h;GeHt}GIBMGg{sal"
    "Oe4rOiikQ615+u0-Y)l_ouO}J&Vh<Vb-tI{a!yyoRsjDAL-#HTHjn>KC|PnlQ+EwZUzZLTW#IJq^o2My{Y<K>wBt?`QiE@A6pXd_"
    "2vnZlaza1VJZ+Hy$cgw7MV<Y-`3jNmAGRynQ&vkaN6fLunrx0jbYK+p=zf;wIG!l~p~pQEQ>?me1~oOc)Wfz12qYh%;`uiR8Jen{"
    "1x+cXmr02#H0P$<1tAAO^9c*oF8G@7f{}P{6xz(_VUpk^U&kmxWVFr@3b!x6vMF(stEE6nU=wKjv>k@usW_zGS3~4IJGblBz#0Rh"
    "ySh*JBRZ+sE@r9>cW4QcL&qf$W`{QFW7EQr!7xyj8O@ZE6+s?#p1(}f=JX*}6wGn<UE{J5#uS4>{k}pZMh!3x2_J{qIYn3_V))W$"
    "l{5<eVlW@c((NF8z!{5#A_X#+f7<vTv~!io6PtB%(Mw51I*~lDFlDhio{mq@I>!aocD*@AF+$<kkJF;Z6!i6W#T@^b28uSgwlhs>"
    "W30(>ISeQa#OA=sNrsWn^8bo<N#91+cYp;IBJ|&tufT31GSDb#8$151`fp;Rhmw!Q7Y#0fpW={J!!D90h2NAUS+C`gpJY}HQXf0n"
    "Pc-z-QNF{94HcSqS28u{y9*PXw~M_u`(D?4!;miS(PH%6i;PAGYLq8qh`N=JJ3`d^c28n%(z=X6qk$(ekieX0CY7q|2c?`Ue_Zi+"
    "x=W4?G{mHVx27|yBbt*PU_R(xp~5Q2POkbibO@rGC0UZTmbov}w1WAb=rNln8})=AhQ3am7zS7yW!#2#a+)UYOn6rjIG(%=zhP<n"
    "90{092d2Qb3dJ2v5<^7-RhAb`&w=M@lNn|)#N*-%F|U89BRJkQi{V)K*EY8;#prbjki5`$#{?9%CSVuLw%+ONlrGzFivl4oV@Dm<"
    "nyo0~F|I8W_QXf+g1yZz5E9XvaZA=8>TmNf$`Gr;pL?4{9gc_s#eE6Je;l^Td<$)Ip4Z2`6kD*A@=Tc_g<FQ@jSP@QbaN(w<EpsT"
    "SfZ)X&v=m^6!K3JwhMOaMRef1n)ig0K1wqpSW>iN%vO`3?Cx2vo0?h<?X^uSGhy8^TSZWfs7}U(6+zDvs&5c-G+r*e<rfEbU`+4j"
    "HU}sy&f^)gkp(HAasUmiC*N(7LM1=oUI)Ps`)!g|G7M9OC_~@WL(`mbV$l5{-AAxh&?K{6L>piu@d&AU-(<QNoGH>j2m4KRKdmGi"
    "-p2VaXXUQ%SK(E20-K3QCJ<GRVRYWZ;QGX(E4)-jPk*gi`v5b-wr6m}mBpu&1G7<*r*cZ=1=hMuGsf*El;8W7ki|G=w~cOvU0X?B"
    "Vc_2Ikf_~wxXFR3I^%^WQ^}!IX~4@7FreVpVA43Q{Sb^LSTn{y+?eEWVh`uaJkZlzs^U7dcZ4VK#WIdd6RW&H1l7}=p9g9kl)ot{"
    "55(cKdO&;e5OX2#xED??=j2<fk9{`Nl`>4f;YtbE8$EV7;WBleGjeH40B-tzKT2SZLNEQ6@8};4y}a$(-);q|;1K*zanyEVW&2b$"
    "u<_da;=bE<3k)d9!9y-h72mDa7Hcy*>EMbeiPdc>7p0vK;x+mP5gO{e$ibGa-L|<Rr#KnIbz`@&Y{TU%W}_Am?r;uya<Cdll{B;&"
    "X+zaYDShF3YdUu-&59#n?8FhF2dx>8lQ#sgyZd7hJ~{UZV5^SgIM<M$4sMKJ4PCo)f6>kVpm{tn4V8wnU8KG~&dpjB`Z{!Gkodih"
    "A7LUO0soRRd`4#i3s{EOA_Aiz#L9%Z3Gg}q*7!RfKJ;N#n>}Ikk*u&wqi7dCPQ}*tt0#qZnD$dULCLpe=}7voOk2f$Z&R3uB24og"
    "@L-EbRcUFGjsW#1C&Q0mR?u;V28{`$D{=d5GT47_(Wy<Jg<Dh#cAiF8rMf_?JqeOT(+4R?k33-W)fLSIMoLrkh*MEHz?XzRPFcV;"
    "GZN6Rq1HSDzk=&}a?gj7-dPd@#Ho&WS4alZg_cSgifU4Wq)!4}9)T@eSE?+o@WVQs&}kNCIV7nJ_lx-Dy)$c0S@tzs=7%q@82r7T"
    "d~$P-$UaPM=;)4IWv&A!9%@AVGZEeI!g(HOfK~ygFiI30OXKF>#kS^PGVT2$7$k7G<%p>`pSL)jTE;10&rEzcA)o0vZuc_57dmF6"
    "_yEwBGd``2{b|*6h#kU%AksjR9`<Jr$<>{z2(nzO$+ZHX*0B5;NyvV*awjK{+qD%3Zj7+KS)zqn=gsZd^d~qjnaaOquUs1{e=kAY"
    "ex8gwdny#yBn@>n8ss;)2B?IhpK{CCw{elIWuVC5i=5hsQ^N-GW`Ud(&QP2w8)0rc==nI}DRBBw54D1`ItB(@TJMI(6#O-~sG<~`"
    "eEdk3ARTL0FpLQ`F2PM&4=5b3h%oqC%A^hL66aU{_nH;+0m-7T*4Kr*10}|&K}%V|WN1$;Fq0y1rQ<FwQUX+kL%ST1!rt5RI8gAY"
    "p*w+|+=2)s3PWCoApbbiZIifoa6dTURODXVD@*G4PkS1IH@DAP$`8@?=hH|+;6826nuc!=eghnhXiPUmR*W7UWsi`fbZ^*BtvuC)"
    "&P^4IaP|qlStQT>A+II;<Y=Nm8@I;fuqWgcps-UM!(Vr2=Gs*fuRB0HHV<5cM<OTB&+G{$7IOrtW{OJ2pxv`TdfROi3XFI_Xi1kT"
    "e?WD)$4Ib>q2xv84)}-+IO~aqWjN@7c2rE6^qL1T#D&MUcd89p74)S4WvYrWb67(#*(Cmh9AKj3Kp|&^Y*-FfO&?~pju#%&qrr<$"
    "4uGLP-!ZSa-C3G+;-DYCpG?IEm1&(9KTzARGv<jf>L-ViP8}T#cL%0hsm<)cD70HtpX<5IfqJ`l-nr^(+L^b$VqKoaz#H}SbYQY6"
    "ykDy@TobgV6@%*F*;MAb=GHT$b0-W1@?wMChojN8*@Vk|WtF8vequ=;1mcCDe-C(dkS?RBF5D^TggtGxs85}X$UA7p5AIfFbLr?f"
    "GbsQx={#8o3rMQ{(q^31(ROV>rtBdQd!;N`Z5)22SAQ-ghP;#*^J)+@GCRsIbGh~~0J);zPR_qagSP+b+mMx0@aVQYz}U(sex{mv"
    "3jn=@F3>L0A}*hq{wt&i5Ue$eEOM1``O*QX_nGl#9v7ILs&vlGgViiQE7f3WX4$i6Ie+y|*uzC>H5k~4_JE318US7f$$P!4{$jH-"
    "e9MlVnirk4ymGo`;AQWE5nCd<@BXGifC#)<+6f(TYD{5hI_;{x26jLO&zD-mrb1Ht<pC~@C1wf9-%(VhU~JAY_)Tk#auv3%#&t`z"
    "MPwweCImS)ghamWi>3db#6Lb;<zpsh)<N7P;a8CzU!&%+hP@*YPQgaf|5qnlO2cZm%0{$l8C)w#Xi<uR_*`=CHWcGFo}w|0Wnm!}"
    "%$Q?U;%ECf88k1+3CtH3lS)}W=Zy>@Dg>E_xzqUi&LMu5!JO91keWYtl@1lzbL{=!I=4H7CC2qugPY?TV2ttnkU{!3TCa(q<71^)"
    "4i`@{(doOr(V5b++tX|l7fObg@BK-#@}q6MVO=nm_H<g8A$3CqtY)sD9M<M#W1+hF2}Ij^_MDU)dX`m&Er$5FQ~{Zvz`c<v0BBj("
    "KW8Yt$`;dlG@w1?IWQc-onB{mb;U952vDnn=fXPcIzd`mTU7$d^Nq>k3!I`uO<f_%u7CFIJMS_0s+O%0O^h&g$<RM09K-KL)u9_2"
    "{UABGYu5P$WHfNi|9mdgtq`d@T>S5&8m!LOs_iX6EJB0w>g-zex#9u=tU4gtggB@#U+0A$y;nrN?O&y!#7AN?Cva%=M_Ur9MlYb$"
    "=@ITI8fcc)j=!$LW?Bw^*y8Wg>IQ;T!^Tcmt%O8cR?1|393@R6RibLVf(e!rOlZkb74xtqRqj{Nw&Iah;c+YbGohKiTI~q1`VC&|"
    "-N@*tmP*UQ8=<Xrb|rHkd$0!GU3qG>Ujt|Y>9+vd>PXz|=4X{E96x;>xlU8ThJV*^<eQbr9-MvA67M!?fs-RtSaLk!8!<nB3DAaY"
    "Pav{#KHmGv`P7~Vz7A`?*k5V*Mj5)s5`>&64>j=3K;rcf5}Au6%q;~&d?EHgmh4h^=A~m!KeQMgiri;r7()I0%jG3wC_O8g_Y%^r"
    "-Rr)!EGe0CRj{zN4rOChPyCY>8DVQyB!D*SbvyuwEbVgJ>9{&J%Uj8$;c$F-D2?^%5PwT5Yky>vVb;mr5<>~!OH|b+YWNV}hB7k0"
    "pE^6s#xUhwu77g8w9$>T1Pjx|Hd>Tq{3W?^r~{&Yq9#E#81hI6V<a>6z%rcY*H-tB<r6bV=sp>xtcwB%jG5YQfkMh5X06IsUL5yR"
    "=bLJIJFfhl0b#yY|N4srDj>~jvOYgf^X;0>N584v2I4L*?I)BKJCrs9$fCKHB)DEb;n7a35Oa-x6m%Rz33S3KRoS>`1Dzj7tvMDQ"
    "25qaGMGJkrT0l&@rg{yH8n{AK1)Z!Ova~SVNe3(nkHxiwO{je=0i`@zarF&JN%#gZ*BavKBeu^<po;gd9z*(U8KDnub6Gxj>(|^Q"
    "gyz-pPPONPY!(t*G{8m$3(knEf^l>Wvsav-KD&3XdoPe)^`2cpE2A^er&Q2KhQezBRtiebXH@j)8w8`}bPb~hgOPjD!I{T+5;v_h"
    "LPs>S@Ya~&n)Q6hjocW1Axa665zxZ`i7caDWJqI(0kZN+!4IYrd0jK0$D$W|>RpZ@PQJp}9Zirzuy+!(K8|bFC;Mlo#?d!h5T7BV"
    ";^$a_2Qx9s%D9|HT1A@}dm3fF^NtN^p8WND3%xRvsAtC*CDIHF-}P>CSE4lZxUn^A7#Hw$N<*p<fp9~JD4?BdFTBb{a7uN>WT0Uj"
    "KU1*yq?Ceh&ub@XS;1Tq+lB5pV*4QXW5gtPmSL+|qES5>7JhG|*7tdsg%nmG2YhVbHexXN;l_iMVDpicNQ3pH+Z{+ETJj#Pc0r&u"
    "TU!gbN!~#TT-qb8Kz*}wjfGleYDnG1Yj6emy2e_MV<Xa1dv$Kw;<h8I6q<HlzE$3jRJVQ{A4t9Hpe>GQqOdFziK1N4JFP_Vsl0aR"
    "^WVx(mJYP7cj*YMxF^>Ls*=h(`cdj88rLXNKzfmUss!lUq5L}F$v<l8Xa45Ugi#y>xw75n$j~d;SME4FKY({x7)9uJj=F^R-5$BJ"
    "*WXu};DY6NjZ5Q5%v6H=BeT@7YrqoEVrd$CDno^&h%%9(fBP%{+{KY26K>``7_J~Ilf<EO^D5tP>9<yPmE~1T6rgsXObqsenD`NA"
    "?iX2C<;FNz8zB<O9L-T7*eO1rQ(fst`fZ)|z69G6X}IQIKbacFJzK0y<Dn4d7c44~Zysy|a!`zS)Y!;AXy5cHoO(M(*hC)LKUqbh"
    "rg*;1T!l`XSosKIFv6}eYq&fb+oJZF>KZ@k^<<D5t-b`%iJz{4sx>~r=0;Fnq9hio$x5;X7rw8ufJ%-nO-QYSX3ji4z4c}v#)nDI"
    "!svv{%pz%U*RhCs)`GWap91|~@amvbN@9`+1xv?veWe_caow&3l-JE4u>L`)^7K^yx6h>BC+^?IFW$aYXGBPlZNIEV!qlY2-Oc!<"
    "`Et(*J=gI{o+j=!wQAf$n0K(zdj)1kiox0*m_h}w4tN2CM)XZwf`h95u;gWKiSLG<><Zr3W$ngUVXdaQ(r%t$*<(&zDaSofx~LQ1"
    "NOGt_yG<DQLBoVh8N6Bz1x=s4r@p*p=|=lU3jC?upW^rhRM`{5f9&dRjtg!<<P3jq(#l#XOG3f}r*+jI5|awjX@)m=N2Eo;Mp2sw"
    "QoDv%P!<Hu++anqfrwtf!hXyNU3+cA2x{J<0Gj6|(oktEpO8C3_OyqAX5Bav&X_%H)VcHoP;|bWG(Z|IcAM)~Jnj$ansDRvOQ745"
    "#>8f$HJve}_OzR&-prs(72KeFcykR2d^UT++t7J{tn~p3(CMuYW%Qe8v%#)%!)B$c!(@Kjer&%`7yU+h0WK{#PmoR~p-imCQudY4"
    "p!;7G7H%ss3OJ#g5WB088%<=@vG9{DTI*2=%_oC|@6ojjJcR&ZSb=bZ5r~--uoqs^I>gV}`_N8Q1SQ}2&2z3ybq|8o9ST4;IWSWF"
    "M=!8867#b!imoe<?bcvey_m#vLbrzs;wRE3EC`q0xG$Za1SYQ>l0tC!RfX%Y;tCNzhLg#uAFC{GXM^(peXsBMu<)rbq#6;E8g-iY"
    "2ydhnaU)78mS*$s!&%GWT<`||du`Qp)ak&uo_OM-^EiL8As&^7*yE;mH1Q<NKMR|Djk8QwwRj+%=x?GMrMHQ8SaJ`h@T+%e^RN=_"
    "HLP&MvII9gUVZd;uu28XbR$4z%!!M`3t<TSDc3N)g!?HBRivfWJI%Z>;m;`)vRb134HqSM$^cz>eehDG*@F4vS%g=ZO=0PdfL%B8"
    "p!|cf5~7}7_4{JX7R+#cZniWmryx4{LC#Aj2K@pIjdeWi7AM!FB^q`k8#KS!*R_#3N3ZmSDC>h@ui04_qGaKfaK+JaZoLN~fZH}*"
    "I<ZkNdilf&4dvNC7KP%#okgKt2Hb3Zc9a|aM-d2O046uzJa*o5(LHqO<>?S#Sttlq>QGiGxa}$92JO~TlxX+?7+lqeFt~Ct(sSNo"
    "nlVGd=-A;CjE>0rld*9q0c)uQK9}w{w+`Xiqnc1nu2?4jz)gd%P~LlCvzqtDs?Gf|nGviy5#lfw!vk8`6>~#au)lc<?^>1|FfxWe"
    "h0jis54Hv0&!f~QwdVrrez2$8?L5mpM|b|KnP4mZTTMBCHugURrPu{$x22?b*hvFe;@9AhG`rH_5W|8%R_359PECFp9Yj=l;Z+fz"
    "*c5)wLsPwH@Uw-(&_M2fg96G2(4AjVfmrkoP8Sdd<z~n-e5IeDLN!%brO!9@S}E;59HUtEOYUM1RswdaUrIXOSP++1w{0-_N*PQ3"
    "=BssE`)F$jVyl=M&V2RWp%~lPXN%1{^dk6NnC=**3A3IVbg2OXaz?7Q>fscVpb+NG#K&8qeHBMJD7yn*yd%Xu+@03dc`ySd-@fux"
    "Y<qOWxzukK>J>Tdw%Qk!xJ0Xp#M)sc^J!4Nj_|CEHbh+8&(UZ9`esS1@5jOfdS(=#FW)m5*$lq>Wa(0V78KZV)AeaC*G#g%)$Q<("
    "hEj0d%h?d*@7HGVfBAY)g}_6c(U2_sz)E6R&w^tPdi(9%*d1qhf`M3E1rzxxX4P5SeA12&Fd928GGU}+Fr8Fe&LFi<z@>!+-5p%f"
    "a>aJ)q~WHqgFf;xR2}8GjR7MpdGdw!VGGhjj8`YN&&J__cpI}X-!z_B^Sft&JhK|kyuqAq?!XIR{n+Y%Y~5Fbv6Ss5)y}H^$X-$p"
    "Whf2#4$H<OD~@?<_H1Li;G4h5xXp+nCL}d6mXkh!($MLDg%LczuMVfm5Iw{H474J2L4=GJR7Q5ZL#rZ?X`cDQ-?6N>u74uIBsT(R"
    "a3}8kl#v#SDT|1%&(n?xknk-=NsH~sGY8nQ#?jEhSpFVzLOz-@2G-1^lw9}PJe(fo$)M*z5kIk;GTG5!d%wY-9TN6gu=P{R>;ON;"
    "$}pUEs+PO$(B0nDdY7*WN@GHgX8L*6TRb33>c6eDtZ5L$8iIwR5uz+<+dq0N)HKTA;SAQXd3+(-3+x~oIslD4cfrboNT`_<BhNPB"
    "MS^ApC#px}h;tz#xw21!iCu_&ZYIz-<3m_qk;qwefk7*rCoNiR#>htHh$$WU_MwtBc<bYl)$7>rlY}E&9*9+rPKjFuDyOR+frqbX"
    "ZBz`Go2N*1A_J$j?YLXMvh-5w?w)2;YbyWG+96^KlCo#TYeux9rlVOSQP2nWZH6Ax_@Ivw8CyQkfTax{JEs|Jf$Nffzg@U3QW*}r"
    "Xl}n_KOtcB26w$wd42xf=K0hl#ejz^s6O(4pCe!jUA&KSBvr{qLpa&y^f1B(1cpsdhubK@)~y$mfu6#LSNZ80X4Z2{e2vddlc#O;"
    "C%g>M?buo`W;IF5<3BA|0EdTJy^*Hw1CfcD8<x3iWlyu%-TyFKJfBt6P(b2M>Z*m!y-L`t@2n~=0Ji@`nv>(v$%RLtf(l1QVxau+"
    "N<cm=esKnrzm^4|p5XxW79%I_QG_Byk5>#YRy>6f9HP1|Q(ubLMyx!<TGFn);{X^fi30;g9ta4wld>#;t*<*Ls0nYz$PhxBgh?>*"
    "j*VtR0t+M!b={eyL1;<z@{E}B`QzB0Ty#I7K&#Jz{8xFb0!j3=c?}`$n;_A#xj8VFC7(iaSwDiIJ(LcQ$UX|eX#YV}4_C<LvUhqz"
    "#v!JYLImr$(NtjqUxkyqE^kWZu(kzC<6NxDEkt{C;%n^rH0YOU0%ovC-C56U4mt$$-783ciDY?6<3VuVQ=!i5!8S3jA5k~<E~01d"
    "{@}!L8#a^0x!Y?G0pVo(iUzFc{y(;<3R;Laoz1B3O^NTMY)ciUOvqUrse-e3a0y+GHyvY|^gQX<?h5z3w@H>4;Nq3I(L`q8KX<O3"
    ")PWdFDI%XD7T=I0c^zATk2LF7xVExln$}^oUK_;v0YFDP=>krp9kE*qqk877DSP|n47bPdh$(>>2z{cN6t34+?J3ylr#NO6loxik"
    "xgnEP^+Dh@B04-#b3{NnT8Vp5juglBc#m|#)<wih*og~*A6MUJ`=nf#ml<q#DCRr&rS$`LId_}~oC){W3<hJsQr64vg1It`lJe`("
    "i10h>RD)`B9+&MoL%*Z~p%g`|BCC_)rcZfLYJIdcNCygeA_QW>X1TDBZiaEf4N;(g0~3t4ZnW3Y+_u@_Tkxo7>Vs+i>VXr+@<y<+"
    "hNSmA)3&>N<1uqOmVKe1pyvJ2seVk`*QRHF(w#mYv_?oL<3?eV3UUkgq9K|p9l<n8C0NLl7WdLGLq%6>>W*Gpj2({G`e#nL3u#vq"
    "tKUkt3tuVaM=|73VllG5`HTKYQf=9n_zT}B0fx8BH2C^rzb^l3;q)N4i)R@DDGCe{m0^FMc=v-fPo6?y>=ZaZFC34*w=Tql5Z{eW"
    "$8K}|MO$xx47vyk=4sIs#4vz?&-?fP73Fs|VJ5H}MJ~Q4F^AK8*)IUY@j_ZvcsYL)PvMo{KejDz`;3A9Rw|y2Qd3t5^5?}Ou8GL%"
    "07N=?Kh#4o;r|3bvb;3Hdz;5uhzH#nyrV)ZU4zH~56QC`40~mHm<z<~PePt8&5KPUU<fp@7UqnuR_Z$3>FeU~Z+cC222QP6b3+RV"
    "-iy;?@7!77`p&p|tC`u!dF=*ZL^xWDIvBfKv5^-q3;(P*67`Jh%J%OUW3u)o<hc{vmTBSnF*%wi`lnX9GQ&tq$^5v>z75~*keZ#1"
    "aDYP+voqX6ySa*D>q_Ii^46sDuSV;_V_bx}2)0rV*<5Ffe>U_d2#5I|9{=EN4x@Io;@+_~8jsQ!riM{*u`2dXf&Bc(9+q}cwU+s^"
    "D4%n=0pVCYDN<@)o!Z|igeQ>MNGXjMVr4JM@h|`02WDO1*;BBW1cWnPvdFNRG?igZ;v=pwZ-auah(QZbt8*jJSz*Sx`*Ch835Hp!"
    "s>3&ws&}3W;X>xUBHAd7Vsl2o#Se#h+ry*7JA$su>r6Wh3A9vd0SKA@VsmqE{#cjD-@EQ0Bj0E}2=qib+KV(3Ee{32Fvh84aU9Rc"
    "j@wSUI|#g@@)r1>Otk87;h33)NKzR$bg#3XZ3aePA{wwysYsurcd&#R?V1H2;SF05W6HYQ5S@Wrdd75QvTOM&1ZLy8=)lg5;@`FT"
    "k->|GaCp#;J%KZuQrG2ov!2L7qPyN%r+WEipwCuwvSe8J05AEBMK^RE?m-BHWBY!0Y1SxaE>1jh;M{;dBK0ZM<mUK0Kf)+Y7Lt=q"
    "(cN4{lu7GiQ#6BqG3Xr$sNm(rtnl6U1w<j24(Oh6H~BR~@jt+5iUeYr0y%#Id@~P5Oe);kM*qb8iQjeM@t^YQa#g^?s2m~6TPQko"
    "nv{^$#j_F0h@@7s<rFy)8|1b9Xoi;2<GcUjtX=}A6o$Uhzbsji48@vsvKC$lfZnVSQ)w=#71Tkp!;n&PW=QsF2`V(77m&)3hMN@5"
    "bKp{@!`u8Yu=lxcLTEYt6Y0EG!y5l&5fy}F8#N18HO<=}eRzaBcf)|L1lzQc$EwN+Ue0aw65067(2yim|8xa7W$0w$F=B@IcRCop"
    "n}rzVX1Sy1=HyshJ4WvDVjLui!8@+I@s(Z5vxmE_YwA#r`2>d7R=wCw|Ba0r8WsyyFo<xfoenIXuIii;;dM9{)6K?BnGw%#Ll0v("
    "G2%Hp{0v3lh$c>Xyzv*HjYn_Q%WxfV)P{fW-TfFbC>oCjBVD}mwK#n?&|qcxQ1LR+4o2FDe>OmtRw-_zSQp-GJ;a6<c=;uTHS|nX"
    "oGCI_cfzY{5)0%vF{vtT$px3z(SEy`5o!xS$!?0}-?{^iypRd$TDbZoyzs=2CMmF=q`rV=fa)isM^~`X3!?P%1!_1SI^E)jFiQeQ"
    "Ex#Nthg_v|v=c$odPm0-grMpv@!ia6%gDJCF9<;rzHaxNXCr=}ifeHU(Fg3XAwx+>DK-d51R4Z^u6tT>0#!v1R7B=IoK&e;j7gk0"
    "KsrqcdN2YQUoKO9idCM>%H5?8>}r(hs$(x7%miK|8=cvIkFNNxtwM*#Af(^w0z<28ff=i%V|L>P!8Ba8oH6AnAk(3i-brSO-7&~*"
    "+LGC#O*4J;k+izzA2Yrf7ZC)0S&QVShI9&S|Nc%v85RnOj=Ndf6mz0F4m;rgkxU0#%?+GhAhj3UgvXK%Y=A8~Kcig`Md!V$<?OXF"
    "X6CjY6LT~xZ!X8CgFJc<w3kG23V~ew@+#F}I>vw=UwPUrSoD&1I~hC}<2lTQ<d^f~o+7i79M5EjvJNoTZjJfj-Owg}-Aw!7AK1q;"
    "HQiuMymurrVSD$X{myvc8K*8TPu}Er0E=S}8v=LKw(I3)+?iW0$^8hPg9rqtj!SURCBYC{@v_gXzJqkm<TnRc{g2;Gzzjef*r(bi"
    "`U61}VY$JmbYu>-HXU!618{CYOo7A^I1|`EbQ~<qO8)aQedS6*Y`g)vQEb3S4c)GMG#malhHyv>?DL>Gs~Cj`Eknq)>&wI=lG@Ca"
    "^Oo$rfY2w4$7urv1EY7s@#QtU2<Mrey_ERHWj#YJq{OnA)mCx!suQZ=gG{|tfXlugYD%ri#>8VIxEQs?AH`%;X6j-rumpn@l!}lC"
    "F~r44ChC7!lKT5i1>`>3iqsmvYV}uwpHG3U+bjaM#F{Ld%q942qb>hrT~h=^xt<hG{C6x@3ILdvVJslnZ9tvm1Eq;mNy_r4Ec-Ma"
    "N@iPA*OsYSCo0D$TgSf%fO~{q{s+ID2y9A0g?mf>M=WC<2l$H^-@bn~hMcN?@oW8BdqG}7M^jk?xiRT*kj-Hv;wprwMj*Z>1uB1U"
    "@!bN96ofS2kwV+Yp9qaBs@1@3NPqjmfq-w>JHrJ2z07z9NOJ9U+@}Uc|4vdk<VG;MVX-SQ7+s7J!DS~MStM})5RN^FCKG6I25-Pv"
    "+%^EZTVEX7VcmOg(y)sSbpdDZ^ybqkf|Pi8Rv(1;y2wV$YGd;}tx^Uc=65~z`AT#1p9hpHgyyh1e&`IeMIRE|AL~?nCRE?BIm@J6"
    "sz1E8364x@Yp)eq%hhZ(UQYn8)h0M+kS5#^Xda$rCZ#wZ=jeVPb$hXNr^os_-k1qTW}OW{Iig;+@5BmtLC1X95p}aoOei#2E<k^n"
    "wPn3Qvr=Wg=z}XXR^n??m~kz?L-_D~<;RL$RbDq*lJQe$T8}R5SCwDEQmO($O(yLE&xrW`#EM%S@@S2o^_#A9o%}jFg#rese-@0f"
    "7PU4EcOBnJ%w3pNZ^Wy|04qRrT@FL<Y_&+LgMXRArpWPKKO*E@;Q%R3-d@*y3u@SgYU2k6bV*ru#{k1yOMCn&XI2>Gbu&qxBc84Y"
    "3ap4WL!we@Iz(YA`#eN_a!8cVmjzLcrH3N}=uyLVNI)qBPOf9HYv#8fPxa<+*<Hx_*_D~3zoV9*oB*slbg?7in7Rf}@>D=1)~S*h"
    "=I!0RB6GV7=wL=#lu96b)v5m4Nfylt+yM19z5)lQP8`1@Cg6!ZdbCwpnL3BtgH7@8eqe>(f%|7`V3U#~8lxr*S_zLSxke1M^zwS*"
    "_7(vm*Oe!opHFK!#fKhiu$p}6fUgv}Bh_>O1dG=}qTBqe)tfF=iI;}(#)G+rSv7kIEm&tYg{yjHaJ7)Jua(a~u)ULOLMX7#VHK>y"
    "?Vg(j<-jV#o5F{y)Fy0fOju$*{DYlYrl|)6_V=5O!cUMHGn96wV#c!-prU+Q!Q>(cV@;dhHW35quZ;Y~DTaGY<2=|s@kYkShVjh6"
    "Bg)#d(V%UW4Jk$fh<F7vD3SKk%@<ecDmmnPL2ac4cH+mMmQe+IG#UD0uxPr6RZB>NYXDZ8N!oXYkzGEfst87{jhVVE^dUfJ4F%n^"
    "!qpZ)1poz4yiK;OssNDc`&zN-D$)((Je7srnmj%2?{CLCDSu%j&(B3$;e((!?L~FEzE6#&jDw<I%*gnsBM<V(^@r2j>SEw3=TM&&"
    "LRLkznTfUBnb$Q&hS>oOhvSOE6{EH*n4Bv{DNWk7fJ$PbV)~|7E}%d-s5NMJn-n+ZPMsC@P~#>KMLt(=mD{3QNDHv<@}?HY16krC"
    "fKf^2e6yGiv5nT1=d%D7{3h`w-U?@k_+;*5UP#8BH(PN%TM!tr>vZo!-*))13q}bjtEvlh5_3`HU}VW(_*tpmr~QGSj*oX*LIsxE"
    "LHrxYWW4?2sB$Z?{sRA!GIpaLvkbMt-%>f8^gGspuELITy(HD<WyB!<0GRAKE;F;uE6d6CI9<p1yJYK!(`U<xbW1s<g9j#~*ytq`"
    "$i};zY7zq49l{mxkm~ME8X>B~_F@5u0?pmIBtPU@f9y#8&|k7?sA|f3{*A)NW%e|5ykT+fQv9dpf+zvbTM;k8dWlUuVkUQsEeQQE"
    "IWPt~)r+qFJh=|WU`I3RM{QNz4CZ0#VDZaH@@sP3H)gr}viWA2+mijCz*@QmZk3Wy@xAhi?NE!In~)Z;uQF#1ty(f3B3+)!_1~y7"
    "Uwvz9K=yqR;3VgPd8O|ah}^>xpTrS<zG0}N)zSMnGd#5L%09)(e$NP1?Zw20&>5HVdIPw!!&Fxt7F3v_11bBZSp+S{l_KN}^Qmh0"
    "^Qpxsyz;b7Km|*s1H5UeBy`#m7tViu7CT0Biz(=;mJyGh;oSl%wc4uF=!e>v!6MD*BY<`BvSd5Qxk_dw%92`F*POZ_lr?h##=or#"
    "C$PTpR8a>Ne4Y@1iRnXf$PqATE8RYC+d3@rZPV~360N`>r_i*9fx0**BT<oze*E(xIb7O1KR9?OWa9L;&jcPde6kE-!OfmJBv1A>"
    "@6?WzAMdza+$}WK1uzi{Pc<V(E$*e`20gX=hebTxR<2v7Uxb%<AZ!9~i?Ia0aclAF7@l=C-gpltfQpqi5xeogI%>AWOgaI0ezAdv"
    "-Dc{$z~X~sxqa_WM90l1;+%TN=H~#8623Am_Vd<WOv$^Pnq?P^0VG0)_!Jq8z`{l>=3mxmbluzyh{~%z7nbGJ;R`(8+!IB12^c#P"
    "zbqP2ng)l*&61kSCSityw(PDAnnfLhC;|cuZdt5-DRU|}`}RGvR%>>%GE_KEmX4N9%2hfA?nvAJ4RI9a(^%^(S*0#Klx*KTAHXz*"
    "d*5jI_v!*8B0{fZC)2X|VoiJ<1q(X#AdTxA<9#V5h`I<>M8&FhO~NA5?Gt!dVJHEl2%`_Whh9B`IgS*DDj5}6pt4QzI#88+CWv+#"
    "@fsGmoIR3A4$zMTbGSW4P?Z$>a4a2`MAKl+f%p@tRcf~}vd=Pe7dCvnD6pX4F-b0BWd7-#8})v5&4`GT0^|$RaFw(ee!i2Ogy$lr"
    "0HT|_Knz%*38tVhwiHnXtDWiuay?;c!^Usl^zE(*0{JaBdpp56oUgz|t!Eo4Y>?Y)_(Bw(N$@!mky{w=K+r@gQIw0%vzlRMiYvEw"
    "8pmFrC9F3_j|bQ?4)&H-AdF<%xkx3flFY2+Z@FlzifI|p=m9Xj8SYJhW=eEbvE$P60|hhAie-%P{<~$kGkvc@jZT?oib>&((EfWN"
    "8P4meroRv~QzCFUiJg~rB2yhPWhj|zp?uNTYpGI%#jlWv%a}|n<CF}KR1yPBeg=oz%GV(9^hvCPOhm~tcnJm?b9tfiIvye9<rIbv"
    "Hg0YLu5v&hQr%Mu#yD4QsC3?8q3sWhIB6~;bm8XL&Pmay!*jHEyCjtIRTb)Hj469Tvm|CP8n)53?Cu5sMUFDgACi7@qpF*aK)nb!"
    "D$$jmtX2%idM;T#TulwVjVQ=9@;PT-RkWeEl~bCI{Vd^MZR8P8K4IZH>1?2tsCa43Sb}@<=hI-Djxxz&#q4ubJgcQzMnZolC~C)R"
    "(Aq;RlXJ!*CBge{G7qrH_<CRb=<?x#Z5Gg3T#E<xeKe#p6KbBqwh})>EuH$7x}eL@IU7E79Aw?Xq#zMu*Bi7elnikzk{&O0*`y*q"
    "$3M0WzIQJ>rB8^x|G)h~lBs!Aha0Vq%e(Lo=6Hp&9j*lqbj3Xsvk~K&n4`E~dBO>oml2C<Jy08e#C|@<xa+q_ZAZ6!!IREesW0fE"
    "9QchCXrOCJT3`-EG3Zy}^t*bz#cG(~(B>s)hdFB^E4D_s8$M*oO6qIF=B<;;f3ZMuo)}t4y9;qF>l#hVoV!CMSq)?&90{tx-19oV"
    "kz<NMI$)MQQdYlhSL=8LNh}L7j$O+l^a<ksFDN2YhmD8B0`a#?K|H~zTz$^DvwUcO4hWXLPdzS~uxr!P2)wc*^uh`?Bh^ej|M%F2"
    "LhK7CEKYoW*MHgE@r^~1YtOAv_T4tPvm~Rd(rIP?i$4H_Sv1N>{A0aCGb4c3r+TF0xs6xLtu{ML8;48Op1BK&O>}*el2|v*z{>v_"
    "T=3Cn(rc-*_{F9Clb7ceSkT3ULR`ZcM}qJm)ab--_E1hG0{}JN53pVHb64|`!4*c0=X#CnOjRgL-(!10D~2}-IhMq!yX)&M0@Miy"
    "rzzxIcn#`Xkv^CDu7)p9*B{TX_R+(io&81X{~Bo#J1sIU_+I-N>G>s=Zwb6@r<@NfdXyvxC+co2B#Fu_ij~VDsExu#ZrbBKPm(9q"
    "!;pt^Cja>W?fAGRx?J{*F_EkhtfNoM)BKgXgOw?-ZX!n=91tLk+*PZXn|$nNpYmS!|7^L_8Eu9g+anE<y6>H*Ce0#ly~1+ANw}O-"
    "f;^#ZY_^QML-tU-I4V2ip4V|nl0q^Hbi6c~B_{raMR6Dccgu0?-<dc3M9C=KX7mY&%cXN#fJgGbNfk2`RGaJ~eDDHjK>1x-uf)KH"
    "N4tkz(X$pagRyf+0nO=Jc8YXl6OW6++AM+PMb&O&CKUf`iKNBRQkRpj`H!XgHR$|X&rbRvX@h?*ks%(er;}Q7$u|PqqdTkv>HiqY"
    "-qqTZj7%H0rrI9~<@BSSfc^!|xVS-zb9~;_%sxES!?az=Bujtey}WZ*QG*6}I6xN8`HQkrTRJoXw9<)1?cKXT{jmJHR77bYJK^;}"
    "s%DVZulWLR4HxLc#<rOJ!Oi8067bh&rX)zgGkBkAj4jpOsID5oYP<36e;D<IxU#XpC&iE{(z+$zx30aB<kL7)ZkdKf>y03jCxA0J"
    "zcH7ClDC>3c8KEy3R*PR#T=Ufu4|-=AN6u9XZN^4%NTfqjuciJmFJWa=2&IZomzbSSggUqgVqM~aGIoXw(r=@Z3O2_HX;?fe;~`s"
    "r069((i4+#OYR_xHGABXwZI0D_w@ASHUzbA(@FUZ3OFvAZtfgpB$qlWm@rH~DMrM1FiMB;P)z7l#NZy@1xFdH%&V2|*1vGt`99}c"
    "g!0HJ$1KK2_#qt?CQw42D)Jv{@0S<C4upwa%D{g<*T!)c5viA6FY4%kL1g&*N~B13Fh5V}Np?s?&pHQ-DEeVoKAwp$E5#VchXKit"
    "E40!U=#1UicsR_rf2)BWL2rlhQGIalT+DD%s3E|E0{UJ>@IiUP2Qa#mTi8GFs+{cec-mU~tu|7IdUnSCLGx2%$IoO#lCCoEE8Og|"
    "C}P}l{XyQpvG|%-+NcZ)(bz~rU`GruJ`#_f3s4c@XR9kADaZPH(W<5Ts&)B{+2uM0Kv`S8IaphyYHC%N6edEj!n*m|Ul*zvxiMYz"
    "o@~m=e1gz{^cEhMzU3aEOp<c69<-(fW=x?ELlL#k7ri(R<3b%kewS$;T=7^2H?QlevWUxnjZ-|z8wo3H0u3}&CiweLpM}}K+hE|8"
    "64&yZ>kL=1>6<_EoBs!!Oocb^(o&+bC?gFBTF!5aU#uJBKeVUqp>uI=%T<1^MU)=I6OrnNqwsYQQw*m1KK(DXLnr_ybr_0C8F29I"
    "xdrR)6jTFj^c`L9NhVEQho5Fq##ivMZfO6z_nT@Sfw6gb219~EO2%|Z#@fGSXe6M#ytu@&Bda8t4b@v*TnUyB2VK&dYxh{zsfs{@"
    "Q5g1vIRw<FZXZ>n^-HDwey5Z<H?%@N9~!(|z6mbTO-l4i`OoHfbitl&p~G7k8S7xE!{PnxAnsGAY7WKplaxX-<W+33E`cPPtT!##"
    "2+KbEciP;4MT~g69CCPU6Ar4Jej5#!1rj9OmDTNtox<NjlUw>V^C*cqbbp?}#t}vjF_7`XLN!CytW6V#sgic$ZkanWK+p*b{T3SQ"
    "Vyk#K2_!m1x*U#i9*!m}%EeSB!7bOOR%po<b<<*0pu+H|e?5aL_K7P<h-YueovstHmnew4qtJ96=49XFg57W~mp5ghKi|m5-Y`@7"
    "7qmx^dF2k+m`HcTvImXJ;p6Ht&@YBsaF4?ztcGb_NZ;&Qj&e(sjFI`@kH9H#O7QS>nQbo8bf<gHe)FlR8K+&8E%2bcUULoXtJ&Dk"
    "-j6Yt37~?q6YgZ-zqRFg!hF^_wTa4t|A<yBCTI}p(-t!7Q73bd^hX=NCh|>Gi0$|MNk+GPz5#5<O$2N}CK<RSaPyTS==DMfUmE^&"
    "*taXEhR%NAz2${?nWDxVru(ymwu8B`hSZNOH1v@iXUQ-p{Q3`E*cC8ohVM<SlO3N|B%DB$Aa}N;Rs1d7W{0W-RqNFvcSt_pU9Vg-"
    "%aLkIJ*@)YfW-5@1$t2DPQF#^UER>2j%F(%BuwwMn~6j^O04xoeLaULXfK+7yEe;5nPS#5X(w6E{oWEEx6=ho70FEFt@LOtCQ24&"
    "4j0FBwA7sB@BlP}tc1|y{HlVdG1RAEbVtiZKmWKKboJ~;u_&F~J4-cZCEvl42zYa9Tu@6Y%}<R`ySS-p#yM@Mg`__HOIW{T5gD&P"
    "KJa!PxJ$^?yzV1%k$_@ny$y)E74cfUZL;WX5_P=gP%NE&M6i7sXe*z&jg@)mKOn5*kEZ3XEQ)QvcdH}Igf=A?huyG85J)Z<xg!37"
    "UVO9i>p0c_za~!pK1c@;xz=327R&zj>ciH}+_6QVkuyl+!}oGWZsvxMk-TpsFX4eVFe{*pDsAubHXvky+m1GQ9GuEGO7zl`2*XUL"
    "2=*J_$Layv^fDP=W{oh8vmG2mX`bE9eLvaMZv39_ll;8%JO9jNQ1pLr9Z6_cKfNG3^f_>Zn}d3>XfGSlEvSLXp~w!E^JiWz{ntc@"
    "RCJGkaXCbe-;-i#IoKlbyisrt5LQ_p)7ZJ>7{DOkoCmY?(kyZU(je5F>i5d!f-gKP(2>m-v)oW!rIv^Rcp{i}@nx#JLJo7I*e>kI"
    "LK_mtdZjs9ml)1YJ~1Izz4*~Hub3hV$WlDEP|o4iWw@liMw?p)UKg96<O3|I@e4!r<>f|mo#qtqm22`q)xeD4ZjO<PB}C}0ry|N6"
    "zbJB&159I<YZx%dqhzRQ3-qRy5m&`3*kJ1rDe%oE-vJJ36^xRVti3}7L6S}&lbNbKhVs1@uHF*0^4PXoqt;UlPig_XUjaQxpi+B*"
    "L<|y+e7~~b?8<d+c61b=eIvhnq+mwY%?j|@wEq%3BY)#EdJN$4gEA7f$J8T1l2A9)xVZT|R@M82F>!_H*doG(@*k^Mh~<BV?95Sv"
    "tET~d=I0dDrC)|fOw-fza*cZ65jRpyo_>-$Q49QZinpC*9ZAU&gO2ynbEm8I$2KTW4-U5vA}wK)?8br-Y!qtGLGbC~CT15iMWi<a"
    "yQIEi45L{-E|1$8ai`Kc>;-YRP7k0H3=D@d_zO`^|JuujoOS_5#_f;eYFV6vwR#hU*pz@A6|4jV3af?6$}ev8TiUz~al{9qQ*ht="
    "N39>oD-za@VMf*z%6%+juHk;Dvm*`wPh>AZDouEOoR<bHOSd>FSdL2fE`G5?H!3gx%1w5mRp0>aN*?A_cR+rmEVZlk+VRtog}qyD"
    "ipXYOfL{ng*cEE-R*I@#l>VB5(!F}r_G)z1lk05>zWyAv&zw6N?ogF>3}(BRb>}at^8=azpuHI6-K66*aC>k1^t+_TRO3y)uZiG8"
    "hq#suNKS~La_?+s@N?4*(KnELVBegZocW<#mt6|g$40OaxFVu#=XvMY_IeL$YuRvWH_JX5RDffRmd$q$IARL%vsBURO>R@{zk(=u"
    "OXKvjg8+A4rvlfo_r+$#|LF9{Sjty1g|y7!E`6QxGA+p|&1Eg~2Spk?r)h|#>;b+9m1JO2ly`))s}aI4LGmFRs<8oaUp*!Z=5qQ*"
    "#BJ;`&OU<b$$#7PVHrN@v(w*|HII=-IuE@*krjL_ARR_rTa!cVAx9D6;vM6XCQ1m$L~n+sWHmydn0l5l44U9OXxo_ytrn@)Fh#aO"
    "&rE+WVQ;MjYe{k+G?PNuj|Wh^UJUb>Lk(($_Rh>h6nm8v%&a*WL)i^6<KHB^$sMU(aoZQ+AB3vpZI2Rz+YzkdGcoiQLMkFZG&Ens"
    "2gWooQD};ec`5@*m)7~jTV^uvbL3g9AdTlO{pGzO-9($bs3_g@#r4mp;?tWd=K8W!<iAJ&q&71mU*wEYOf3O<{XiN!JVT(50yPs9"
    "ho2(1PMB%d5gXgW42$jC5>vr*Q%~0o@g%IGyCa_2=CyqViHkbnJemTK=NIVm;dS@R44f#`#`u9>5sD?g<@XTC1zd0H7`gY;!bjY{"
    "aPszhO#HYiPX$()<$#q*iHZp)gRcbp@r6rIv*RHt#0)&#!A;GUSX4<tO54QNx>m57RbeP!S<2Q#RJ&}!CiRF~?lLY5IibDNAm0rm"
    "bg@pcH5d)hj1ZT;?m)y(DtImuy7&g|4g}BgmD*EAjxG04!b6Tx0r)A~x#FOCWF_rdX|SkrzFw4+<c$YMb--K{vEatHT51KQE-+-c"
    "#X2lNy6CnEB(B-lOp=C90sL+ma~GIBrhiwC-NmGX=l82qye{_71UM~z+6RNYfP-^aMYl)R(hq(P#MlerhIW0->-)L%aaeg4i3(hN"
    "*1fRj@A&RT=l7QcwV)V?5Plz1>a;wQd?(<ZP<ue%ag1B=t?|S0wVsHdU%B7&Y2^CU#>vwg>4pK!n&jJx(R4thX{j|c6Tm3&mP;+o"
    "n!{XYG8B!j5nX=3Cq7qM5p}z&x7wddF7{zm*aBfZQ*Dw)XYcTgY^|{Nlh<im*cFc6x45z=iN;w>Dm1bMuRcW=CXpT{tJmzRwh(4B"
    "r`_u_U^#F%sXXtiZlwN`_i06L8@tc8ZV^Ldt#ER_C;_j8vOAW(z|%JI>ujWH6Wb9Jw@<PpA`)MXT-8L7zb6hjwQ9WF)LK?AVeXag"
    "t-7Qcm%}ekxo8K&p8sBHYD<iyTKAzfY!5(}=Zrz}#=D9;`s;<;86|XYwhFC^yqwTb*OMt|z?iMbmtr`lg~F7X?Ofj(DOm=8BlO1|"
    "4Cd=J51i6bp5!TIUZKI$aLyIN>St?zkWRuPaE=l<wNHYA?;OM3EMGKXdXwi!Wr;t+Mh$wNZ!mO0ZOqq&Ki3oX!?0^+kEt+@x{$y{"
    "lis9S{L>XRPj;o#16^kKtsUn-GLw;Z9(4t~aMY(g;btr3gGbSj^BP#Lt+yT0oYpQ`EC^K`_SB&U1mnt2&|XIImIYXK_&vhK`HceX"
    "60p!YzH7vY93CJ%euLy_T@x^|2<?>bP$}~d9yGd~z?h&MxcW*Uj?(3m;|#tdtZ<=WeY2D;1ccM|vt%pg{rrp}LJ4^eX3}D>5EV^R"
    "+TXi_Hwf&lcBr0fM{hf?<mnT(Ba^H2VCs`?31`TK!lvL~%079;c;ua<?eJ#qb9uqtW=}m)V`D-#@fKNC@uJ4oZ*owaaHE+s%xMhd"
    "{Gww2mom%>_t@{5mKXRO{0m8Mo+-N(%?@%Iqh$3dPdbOla&!S(Mf1oaW^s6VBW=H(Kq%s>gI|dx6}bf?=zQ%y6V5VN6%FROUqYTd"
    "-t4h?gpzfSMX)7FTp_568X2k)8?>b<w4Y8)Q?UUz^xm;HOtw;!9mjwV+;1aO4oa9d>tlfuA4a*NF|a3xecC>OK3+)gT`qjLy9U?="
    "8#3^o9uTFMm!;7k0jobKn<PlZ9^e(=;Wj;w`ivA^_J2)p(U$DyT-%+iwcWohJ<!^qELBi}E#3bU@vbdvz$M*9k6fustZDUAV;}lT"
    "QvvN_-X#r$)c3Obdx-Z#?m<;rM+(VXGmF+IPC&<p4Sb#L?_-;@^(Wi#@YaY6l8$6HI9ZuBDTMULfs?*-0proOX$}~aCblC;0N;n-"
    "3Mdg6`#f?BRam~_<ArGok4%gsqIH6|BjRGJ<PCQS%TufRo$IH*0qIm^ejd{-Grit&LzzI%>1Zh>OxIwFbUzo-(v{S!Qf^HfSEGK2"
    "3&%zJZP!g`ap>09!YJd~gQ;S{Gy>zc{c!U+bM2S172!w4Xe&_ETwbbbAvXy{#?e9}b^G^;%gYd}1lt?t;A;*-4p%6Iv)m2V|E@v?"
    "`&{i26fpgjKoHr=OX58gmM*&W2)EO@ULuL1=4p$6OuqyiL-0%3qH!^M*8C+U#YsLwhtw1*Yq70g8Pn@Z#C`=>2(lyJc|y1HzAW{T"
    "=C3A_P6)M5hI~SI>J^=_YgrF`Sfd#_@?f8{hkowJ4$b0zz&*V&)=5#Vukrv_&0&w;jM%6WtOk{hL8&%dvPH&tqz)N?9K7+nrC3j^"
    "hJ{R4gC|GANJtwnK#l%zi(&Bb{m=ClDUqR;;PS2cA5-K))n4rYmee~q;fykH<9COsuT-QoNfrKQP<q-?fd`mI%lR1ym~KnKtkl!3"
    "(i&;$fGQF^R{`y`)+<83nic)0r~F)71I~Qswcl3?Y`gvOABf{e%;i9gd7|!|={Am6+14AqLy~&VSkT4MpJBEH6BTw^8yJj7KOPMq"
    "OseyJKVpADoCN6Eh+phf%U32<DU5~T&V9<FK{I<=e00p?$rP?W8bcK}&9_;D1ZeJ|f~~7;CSA=Tg|>xmoixOr9^5oc;F`}~z8>rm"
    "*zQ)ofC(z_u&$R>oyvJu0xQf!QduwXOEBGHxw#-?b^ZSHj>?5AH{fPbnLfj)fv*L0|Gv|lzpzgk^Ak1`8wHNt5YOt{J^vVYL>I?b"
    "526Cr(l-(hML&RY6z=G#9RQ1{Fd<Pv?Emuk#vkG)n&=8Dsp?gzzcJ+BzAt)gxv3!B^Dc&bS8%I$5cf|u>Cm6|5qHW^+0l!H5J_3a"
    "4wnJu?kZ+J6SLcux#0Uqkuwzz;5*x~hlR~8II5SAs!U>s1Y3y7dN2KR6|7`Mpf>9E!D%w0gtDwZS{bs8CER5nPhYT(;?{L{oz1?z"
    "FfN_p_SHHL!1*bPwU|?=iOrL97pH;}0<X2<40JkW+7h-o1Dxr9ND(NH#OG{9Na*TH^ONn1yChN!F<V~Txkv@<1yAlpcDqhm@J|(S"
    "R8011qG<4z-A+OiOd8J*;jvUX#!^p=jaIvOS|>F4rY1D<$q<WYKh$AGy8_{^ggif|h|neMBCt{yx##Ovs|5_G0UBZuK;dkKiW)mq"
    "nrCuef3l>hUaSmkV+u<cFWNF*{zvTJ)e(KLyhL0WysXNNe^sGXZ=gxS(7|~YNGjia(+f7|O?d|Ojx8DpwCiS8>KOm%247$l%3<|)"
    "-v3)wA~n&;hg_t23M0!Y3I`kqLE(i3N(cQM%Wj%2{g_cNBKr?(ZtUN;PuVl)N7ASJY|RI-^B1o})cjM)>i>E$_+FA(K|474>{9W>"
    "xqKjP?&zlJsNdy#_G1^wg{8mfUgb?P0I#pw3Y0QQ&koeG!pr&QL!2k+)W6Fg;r7r=Ufv7Q-9c`WPM=!wM<-4K;dgE`rn1!&*~e3p"
    "`pe!Zq42#^a^cu$YCw_?EtqERy#QW}cEnPKTBrdF#-`6Z9Q1uH3JNCaX|VdCVYMxFgh1kF8@B~9$u=2A1&ev6S=;Ohhr53xfiT>9"
    "Xe<j|ZVFTBW^t9@oLHF2?f;P8K*iAx9d1iKB4#gRz(XmIp*Sr$KhW?#s(37JeCVnxVkK@13GSYDtO4a0=BpTZ#@m>be{@bb3(jgi"
    "$SB>^Cy`Lqzr^(XvZ-?4aG`#(s~(>q4wwmYd$MVUvPTP~`(_vXCSJE&0;}d~uECoc33a!GUX9d$@i$GGrVvEL_4t}M3RW?Spu|n|"
    "@7BU*Qc=n|8NGftAbF@<dnuR)s4{{>bc9o9jb$=}gXP0%!sg1^Oj}6ge0w~i<7CdYaWxs(4D$P0Gps<O;~d&<W_4IG>%0X-nBqB@"
    "%nLpk658~I*w0dcqhA_ub1w2=au&^_aX_TfFtU*Z71cQ0=f4^*6u8#FbE2+v`wl1gRWDtx&ic<t2Yl5nheCRk=9?8lx)XCO@;<f0"
    "YW2Y}Q81#nujVZpWxMLQGnUA7=+*)Wm=cF_wDO#!b&Hv}|JEC)scR_IcOT|VGw9ZY*ht`U*qpB#r{&~Q*Wfn8W2KZ|S&xOK(Qh62"
    "B(H`O@sDq)u!wagMjTp{g|(fpTmRD8LK&+5O+oqt;X!_KBU5V8Bo}cUGrL^6DD`SU4q4GI&1a(U`-`ndQ`4+qFO+tFg=Z%Tj}VO-"
    "KYmQm2ml6G8V%?g(x_=G$39sZG1%nJArqp>I<tdGi?+Km?P3S()le%MI?$kdoxzLOnLSqqYBzb4eO9d?mL(<2w9pZ%(oM_~c>)FI"
    "kD%Am5pq+z%9TfgJ=dUmhR2c|S216tXFQ>y9tiU&xjTcVH-Nk{a&_-Y8&#S#NG@u=?k>Jh3rXy%%8Ob#18Y6jRoWQRK)Ap;v-`YU"
    "`@y*T0JQVARrIX^5u_lI7MFXmv}PzNYv(iL0X9OeLRII1>yViJ=(sLTFFB18A_3oCDr^Gu9>cYu^^xKqF)7ZGA_&X!xKN2K0kQrI"
    "BykDz%}i1B7v6FQ=x4q$h2QPq|ImK%P0EgSG1#nnIC#z!@yWO0v}3c<K1~k}du(<-_vykmDB~0xDsE!K`ZBx}Lfj^#k2LNxx9!VT"
    "k%}=87yFQB<!D6l9el6i4#^@4srP`wi)AP5DD^dX9v%+HlH;?A^DxnvM2z4md}n{+{kX5jEt;p`Fm>1nZyCbyRnF|fBX{IjtK&&>"
    "1@-ZKMxJMOfF3gEs}vCovF5|E8IvwX<HE6FSU2_p8T5Cl&71Z>mW$kS!b?2C!YbQGqVZ2M@`>V@MUS$BmTR^y3e`nEk#a`{;waD="
    "&+I+Us?b&MndHX<@+uy)Ezjs0^E#(dC&$N$!)_cAHL@48$M|NA(i1$dO)J{*El3&9`3_<(JcQ0<`j2paM%MK0sIR?OqPfDU$(0k~"
    "W}FY8)<aA(HX>R6n8sM*XZOE{oF!72XVTga?A+l@fXq_DP@~k3V%cQEgNvs+%86^`EcjqQX}*Z$%*J7o()+kz$?cI<h1v{Jzo}$;"
    "Go4n5PlWh)P($x*GQgm12%4-u1;Kcm<M!Iwo~aY|QIFs}&TY1uG(Poi`!w8@0sCfvaLkU3@E`n8>&E3fP=;f@Uz4>12_$64e<&{W"
    "Ogb3k2EsmB-Z6^HcHHe~18&k|Vj8$y-5B-*?zxPB2JfA1?+A;pCc&yk;!?9$9tx_l;)_ZG$p)=D(tlR;?^49QgXGpl(-5D3FIb|N"
    "90fCBAhOKISp5q{A~Rkq^GAJa3wkQmiexzjZ=<x)=z}O~X*_B0|9Il(pezlS9Vj_$1XL;H%aZokNJdXvJPy$nRFHL7LX3xJwmNgG"
    "`!_F7b$rF=btvWU3a!R<Y>NmjH?L`rXojcP;SygMTvxJ8$iryl>qA2dp|U6rAH-r9Mq#h7#jQ+HVSZ3S)1P?g6yzt(9Q6lgI~l^J"
    "+J+uf%2WWb&v@AQX+ZrJZG23<kh&q=yeKjsg}sR5e}JAxqg#5qIvAKnp;LSQ(Fn{enhLW5RU<A1`_a*Cz=paX3GJ)!N(%r!yA*2i"
    "EapAlmRsQMCWS@gC#<C}jb#42WuVX+U?eFGXl{jMcq$z?Bpws6I$+iAxSxvRm1rnu(CoXN!aFB(Hc2OH0QkN1Yr_M;acLYYvmV63"
    ">HVhrHs+=G$m%<oLhk>)59+Ib5N>YhB-b(A;?N5&-;2$xT7npV3uFJ6!G%=M7E?T(*l1H1<4izhp0!{acJJ;n7%KWDwSXtQ<#bk%"
    "(>hsKZ85zKgF<(k6w85`RV6vKt@2Aevhff82*imvH_CIbcoU?!!SQrgEvO-YjTio8B5;$gV%>&8V(u$u{$c8U5C`S$<4y)maP@Pk"
    "8<DLt0pjR=W;pF&$ze3Sjivo$lF-TKjLmvMpn9RMR-L@rd`nDi%xP0>*A=a<gM@GG1o9*}mg|bGZIj%T#fDFG5<(`~AbU*D6ry-Q"
    "g^hT99>ABN&8(@Z;y#8~Q2L==*D~0B^Dm#G^hlUvNcG7y^vmPCmkTp6K}%j8hPb4sP1nacQe_aQZ%t~_&GA!FEeX*46fDXFN&Wgy"
    "oGcL^JSe@&Zk6?zVtY#ZQ4d@Jv3`m3#HC_slGA*ZhGq~0A0iI`Oi8I{HxGW)3TmY4oj976xOHwXI&h|%8*6+AjkuMl@idWCrQI?@"
    "WQ=#T*4fS<pWKYE+dw>%9Os5;y=2Ko>+_Du()i1OhuFz44Yx)(v>w(si&{I*)`E7D2i6|tJE?_#pS_Q~LYs<3e91mn?Rd41D&$D5"
    "%V!)d9@%3`lO&NGDCD{!X!bx2e7<ID{vvKo!L(eOq(CRfAHA>{-d_>tgcCbqj79C7SY9s?E2j|XQ{_8|UDfLZ(Y%hVOl{Gp_t3=!"
    "Nq4;VsyaPKicnlZ{~cXaHjXi!d$**jh@+h5ib8OY?_32-ah$mU|COZ`{m6U?iDaJOB$f0_;~++LJ0i4<O7@n9v1k>8$)@#c#Kg7s"
    "m-eRvtxJqui&X^BK=61wL~nOG@7q$IP^6nYifM><^p2b>X46yEfi!LGgy5m*L474G^d=5c9zOWtXV3UPJ;+eQ!<GGi3Qh(~bsW)H"
    "1-DF=(h4_+c`_c#&a+lXTV=^jJfX?fnwLlZw(!@XNku~%*6V3Ha{^=;)ASZ~9(Up5nw)^3S)&svu+^p#{oE>34H7E<<5?ZcJ**FA"
    "MXJLD>N44fP)@}KjdL8%6>zIkQQ}$<zi)kv>ACa+!l*o*QHQW9ra$IJ1-Yp8y;^n;#+3MxPcBgrm^b8X)0M-V0>u#)QdL4i*tdnN"
    "aX6(t;Uk0!%3N@=7f`nx3U>_^_`vxZ1I8H|(8k7Ph^}wQRS2PzA0E^m=Ao%0%+Cba#>}LG`>m)B(4Hy?ZZ(2R>j>O!6oPU~a~a?a"
    "drCPT9ixLd9_C@goXIUYxEJ$+4T^*D@^VGg)Y^q=1@);5E89C>B=fBeJA5k+p1yV0ER#uBk0mn=PEIStLWP*-|J)Ei6h;ff@3{+G"
    "0FCc<wTGMkYwP!>|0i?3=2WSp{pa@)Az`!S=lM*y-VAL+x%7N&(ZMzHy*XTNHmwDv)AXypIu3w|L!>5v!xlt$v?g9^>sxOwpF_d}"
    "BAi$`DNiYK-Lq5tW>*}NPN7>cC;lUKcrPqWX|PpF9~?l&83WA`1^|+OEY>#(k`7o-{5n)dY|H)Dxw`-tKW46l90@^se8zUK@7hUU"
    "`->Pn(7!eQot-<DH|iZJ?@ysTWy6EWV7Mg_e1v3hGR{5J15)=ZEHMYMHVltQ5oV0uTlwjpeM#yKi5JZmx|F(lxOd-O>|)XC6%FfM"
    "-OscwX|b{lI__y0#m%;K5r;siw$H08D(Ng__ypO4tW{H70&GSZF7*h&<De4eh#5e6$Kyf~c#AsjnS|iztYRR?%hI}`JicgbW)l<F"
    "nNvKb+jikL#g#?Dz)#xLF9=jJz5k7O7UhLspUw3sLjAhB;Lq;*(ewj?6%WuM^rA$^pE8DwP3ct<cEg1@n-kP^Q$M;!J3yK8+#Wwv"
    "6q~rZ_)d3{%2iBvBVp_A8P-%ie{H}4j~Q&*rv6G%N&)*T9^HV>Z>Qv!Ro~LxfPU(?4AgI<D##Foo-$JBLt3%B6KJ_ry+A;88#sEz"
    "o9K<9H;7O%jGIc+u3v6%T=-S4hUS<&^RRPWOXLWbpXVPX6Prl{2^L_V829x#<eFu|Ida>d1tFlGGmo@4k6}>9)C{}&6xb9h1{MCX"
    ")8bkPzwjLdtGyn~G4(7-yj*1tv{^0hI~N175NuoDM`MJa;=4qGP?Un{8aGoC?8Sojb0eM?nFS$lTOR{peCX0)i%YaPxVI;1oNIf3"
    "E+MtKM8OppLQBz_Zh-Z`rRW$K!^<H`vppWK$EC(=6AuF?oUmwGhjQqe$uoQ_!IFvk;{mm_dov$fV_De?l&Wh&2H}bu)We5)B|OkM"
    "mq4K`HN1QtJtG0Ru%&UR6tpGj?+&RTlQ_nWKWz+F2F@*{0fnehLDCNe*}S3GLFEGpqkG_v_=+yW@q>$9emO*^iArn*%r4;+sV{^$"
    "y>0&Xdq*b`i!fK(r;tocH>fjDrpl4Zs_WjJjZypUepuGl6w7I~uO8AEh#L8v+&dHa7+t#>4>XUTqM;IMs3N4wJ>%utQW6YQu|?Li"
    "re#32(*RaRf*0kAU70iBMFP{no{li~yh>agO&6L6xkFc#oC~nT3RV7}=8rUI-o$SOM@TJT^*=&1toHT_$th#d24Z!nPRHt58E1+d"
    "U*{#4CAoq8_LpBDeX46k1m3r{?f?L)M4w~}&R19x;JWa@cF_;d5dXqk$jtJ2SEVvIb4V{+so~E1%H<BA!J5dmNvH9!hUA=*XUewt"
    "@h}@bpxS>nEjc#i6CaUZ{Yg}$`Bxy8J9`cw#{6$DAS~YsolC+yM}AJ5guu3#$-zo{)ZP{2wDs_~-08pNPWv|C*d^T6M`;0a1umV6"
    "(iwQMo!C*o7-|~-XXew=2Gsp;^$i6Hm?`T+w?mX|Ik5Zn!t|e=B_g#4JnyN^^eifnQ@OEs9z`SE`&O>ropsyYNa0#DHAYj3vaNV("
    "PZu)DP^F<ey&tX+%+dWn1^4hxe?pXb8D=o2l^`{A77e9h2Kxtpbeh`8IaHqQtrCiO0|y>5&4dJWQWH9Uv1$JM5D_+vd&c8kQ--l+"
    "v8Ne~?DN|IeSLoWFOl&u5Q=yKf~}p)wM7N}4LsKkx(K4)Wy-v>LJn0;)u!AO_gv<9mvvcJ2D8m^j!LQ6%R)eWpxh54kB$Fhiu#~?"
    "KSx-^yCR~UhaxxtC7BpG^32ZC!ig@qTF$!u;>y_pE{HJIGJoqR#Q<F;!$<7?r;bR}?iqooYHFmU<o5(07EXw($F$Yi?(2jT^N*IG"
    "r@xbz=%Yti+w3B@uXZTd1OnSp)t=mhp*M(^*P-`GY8Vk$f44wxYPaBuB~>@RJ?xE26kmQ>W1D|cp*R{^hz#8{P{XF&mpT&hEJ?D9"
    "tAN<ldpeV=h1?ly?uIZ2L0s#ChKF)t<7|OH!qaE~HDIA(hBlxok@!I|N3sfM=g4}ni3xNS44L3t$$lXC+vk=Or{qc{(U~wv-xDlr"
    "6XjEZDNlgDZrk^!x?OVS0mc#gm30axlezH_60Pq)Srhh)N-8=(TX`ptZ^WMR1(Ox6mIk=W=+fNot7D6nC*T2MZ^3L^QBlzwWe(n~"
    "jk$~R%Vf-_3Jyi}BN52@m@P8et^ahm)Ed@<C&CkNWTTC$)%Z>f-YOkk0Cs#~5_U^GXu~RW78zYpU@30WLApT%I1O=&pWG^nhOch$"
    "(+Ia8d(iX-(0pSeF@8O!DjZ>PKrXm}*zV!Z44P7;vN|z>1qAp1)l5fCJz#a=zSs@|KMg&#+Uk{lHs~*c8oHW32VXz#{!G&^>G5p="
    "H|t8-f1v$%ti&Lyl+}r;+A`2uV&w@nY<inW<tgIK&tu*fYw8n;;Uy0iG44y9adQG%a-tOD3|eZZ%b39D;)5!2FFb!A&kibB2he)z"
    "Fo76Vy7LjzEB6+)WrjBl>VV2PfsWDlXPgZRyHrcb{J2`J5Jg%%Y41691Tskd^ww8vH0|K=dcFq<{EoD0+*jh*KRV6@Lh8upVsi>V"
    "P_;aU(n5_^^}xN|zR7K1P5uR30Cki)0Nm3NL#Jeapo4xl^2t&zCqH&0q}%LG6oW_qfNjt3D23ZfnD8*#R4v7EPF6YEi5e<B7V&&3"
    "kG@h|z)8<zR<jnTtl}D^01sL8r@z>S-pf0eFSF`pqMY2fVKc?#4PuE0fiA6P(vmCfTU)Q4Pz`vm$_zC8JM;qhF%o^KcHQuWNTMrW"
    "glPS(hVlDVp$E~qD2u6>_C7d0{~47dgoEqTo@Bq~sX@0Z-m$M$8CsJxzqzIK89tt*PXYw!c|S#R{mzFv2KNjO4&NWAF8S;vQC@P$"
    "8=2)@M#B1%t*OlTP5K8U7@#O_OqHR7(y=@PI;g=-#R%H}$`kYb_t%%W>vK=vRoV#Jh2%z~E6H!;EBgXr^n2Uj225uu$DGkttAwC<"
    "i>n5F#<{14NZtKB!yCHi#heK#<!JVYXN?@}t*^d;J)c5noHzmwieyyMEr5{$c?CC<+)euIzQ+m-uiqt2!3D*Dod%obu)<3!YUtK<"
    "^s$)N0S)7)e4%HX8L<1{!uxA0<wyY<4><yvSScpjLoDXkuu1QY4c^phBJ+4RVzdXzWk#TNq1(kBr8kJ3eiz9FG>6s%fG>G3*M9}D"
    "Lk=*`8tmZ;xYIin*)Kj9Nd%I%7k}jPDKx<IZGQpoIuqIIJ`IBgR99l;I^uCrxp<kf3`S{GMo{|Bv0E?cF42GZrhBGtm`q#;Qj{E4"
    "=g$#3o*@X2@9{-r2CjXtpZ-GcmBYc9R{tIQ0&b04ZwMtlx5vI@Pr&!F&cyE;A}z61Ld3Q-#Bi&jR@&zEx>)!9C3UMWTvCeZS};me"
    "6t;2Ik-o}724doEwUQ4q18_1Ei}-vwA#&_ddE{v;K_=687d>l<g$MY-g>CMuku&lPZJSs&^pRCA>pRfBIy|!6Njww2W6`=wvu{G7"
    "PGO|I&4~TjWhdrc+{Q~G8ss6Rmcx8Sen1VS{5Y36K5`#sgz5rK{EHw0-eV=9kSs+xXZuJs6b<^-Niu(LSDZy;T*#SAOo>+>BV1|2"
    "d^&CJH}wB@GRi7uXuth{VltcQ)US3WAV4u;<;no=igTgpt)tibLAlhw%D7lE?0At@or|geXgZGZg4m1%Wt!RQbvotsQ&JqX%$|VS"
    "d%2z**T({p)p%DXeRqe4Hg#K?((;@W{?#0xb&ue+4ZqzAbzl4#^k%{X9s+?*S`lKkbrxk)3G?J3hg0a6VD<!|_Sar}vzhO4Kk)}g"
    "5ig^ioyj&Q2xgDv_)tfc4=_a&{>qBo(?6)cN`if)09_}85b^G6M~&X-)hRqc&iqc_h?V{mdZY?Fa5Rf>M|w>>do&D~Bo65FW@aQ-"
    "=@?VF;wJ7gAQ=SKA*x(fdGg8Utg5dN5ThItnQfh`<sgHO)wOA2FZj1HNC18Ep5lWe0+V|p^;Dklbr%)QPUI9v`qDHe^Jz4zl7(jk"
    "NM4efH3H5?#<I0*HUceEL3MX{5oqal@cbXGnUI~&M~PH6{;zni)NPC>8ijE}6ZdBWg<w9WmX|k?$IPdqLmLjoFwsx8Pt!gdrAf`Q"
    ")|g`qtuRC|E#8xYZC{BMDcC>h0*;F|QVd9k)4w~Xc>~d4)i7GEifWD>^yJH?hdY8-3h+T4f5QC4Ie=u}icLP<(#41dQGKJ!u?&ti"
    "GodYUjlqQbVwFdOU6H;;D8pv8E=Do>+L>Pf>Z5WQ*IwfA*6`YyL~k<f7J#)M_V9c1>G=?2o3+_fK+cuJvL2b<Eo`{24<^?@vK^Zf"
    "J*#IP_G#LK6NogOC%g&%eKW3&x}@l7e)YZaLby_7J1fwHICy`$DHip5f%V&{O#%L(UeUs)L9C{>$6U;*YJDv-&kpqAWwVWFc0u26"
    "8@0sDGd25^^db0>Q`&5%kC~qKchj4q3Rk`EaMx)zd@vBEra6F<H~{~Hd#qFSrl4Lh#J0_)<LE%Q8!sjk@vuMr4mb!k`?~fSsrOR%"
    "xKN^GmKzM9FA)4TgBBz37t>pT$ULJ97I|!BM*{78(v$A#qi03t{r=`|O+o9uDA#VL5^B&*O<&rkA&*}1Ty4-7>>rR|D#bOz!OJfe"
    "7Aj<|ZBbG#G?cG8sBAuW!~l`XGra2B(=VZ28;4aD_b7IhaF|zu!J42rKT<v<?MNg5ey}8es-y$J3`~=_y>?7z-QAW|D|f*pk3rD;"
    "b7@69m<i+;0k#wm#REF>*wA7V-TVrFn~0q63da#XU9{KFiu!Wgi=vgGKC`mJ;7&noN-JLV9@yHf2=@B_*X04_bn~c3t}NXc_beIq"
    "Tjg}X&wbrIi-e7-D`7jdLM^Ho<y-HZ)rcu!&m%axh^6}JH@;8s5+e0&giA>SD!N#o(lXN`MhdA5#o(wr8uf9{$t}jDp1zmRJ_}|Z"
    "TWl#Y0>q^b(+^*3uK$IJUY%Dt5$WiO@c>JFuZB7%Wk(fi^;^;Z^<M1xz3GO)4dC2+KTdE6kcKk$LooJ$yW;;7Y(B38eSRJwt?wx-"
    "p998IdVx8ltRq-wSyp)oijS#;Eg<lTC&|$?znlnelHNyETz5KK?FB{&0F}iqX}$l3AU8zK^>(H<AXxo(J-E&p4Q{)i#nmQ1y0^q3"
    "drXI;q@f6Vz%zVjIeV1VK{8l8oO89U5gxGaim2@0_n78(wLr1-NZX*#8>eq>>|wh;WW|AdSY6+P6^bD;<mjOFh%<fT_(#S`jGf@x"
    "9f%50mfoDFLUavE%k)}Uj2bw<zoa&q!xw=AYRz011SA^tyz!hvGcp|@3uURPdY^=|Mn;I1VwuC#Lvs3BOF6ti%J+OHgR7QFzyQxB"
    "cjgMcjjpyi6$DjJFX9ZtPx`(JDDF`cf+=$DlK!YT3HdE|B7I2+Vv&3&&7rejDzf2M<VGKgh-U<wqS4KxkCgXw(9jPGjQ%_Y?=e<y"
    "2n=i`E)JwXMIe9vNZ+o0<xL=5mW!u|?uK>x=%I4EsYU;bLhBuWC{c}0$Ld?mm$)(07-uY+OAa{^$PhPXm-{SXKlV^CYmS<IG0H!C"
    "Vss||X#Jm7Kb(OX`SP%d0ZIs?8_XTbBieV1xcH-Rqy)uBWK*usX;bJk7EI_|Xz4)@^j9iscHG}#bw@ECy@=H4I=3s(I6e>>ueBtE"
    "P7sCqLBNa&aSOldXdmD2$Gl_zq4-G91Pp8-<VAkL^V<*JtaU{v_>JAl&iC;~Cb@|T;hsDx)q=gBZDHvXqukpm8=L>+i(aH0i;X~#"
    "Y9DWk<KwvRBhnZm?N!5L4FIvV+Faa`me7D6ft9v1qWiQ%LB4>Ng&3u(cK>nmwE)!Lpwx`)07t1Z!(bn|2V-P4of|r!qM~xi1%WZb"
    "2T8sX4ZcQR$#ufNquiOk4WG3i-YZ+NHKl_BCegFPNoM>w+!j2Y-KaAS#fFwlvS8yqv%y?Y0MAgO#>k4d(bZb3b^-$3m^9p_!b@C3"
    "!7#s?yXgd!IC)DAoPfOO-usG*UGqrzNQE0Zd#%bdU6&Pyf{snrCb^S~8Z<7>U@1v7X40k=mk5K0)`-8dLkrGn_C9z836a92vy2$r"
    "g=ec>1lzomHLca=mIyP&k|1#!+uh}v7~9$m32qV_A<UiA5(Y~J-hK%}0YLRSNG(?gD8+)k5=_7sgO^B<4*|yx3G||$-mDxkER;P)"
    "_tlL)3P^olobLKZ%r*g!u6q&<Xi58VLY0!4#IjSh$r!me>^$g3ZE)aIv(!TsrD2fMwg3zZ5>2gBkL!`7fuZ*z$jUuYjKc%2i7pK;"
    ">?vYQ@B)?h?Z~ac5bz&q7IKcTDjpS5OTa+L(Xp-dn$F#?EWynU`!~c{s1BS0Ej%HzJZJ7i%eSoLbaJRZBg`JEqRC7y?+olt6LC~n"
    "T5IhU>P1jKjj4L-^PF`8bbViuZQnECJTt1(n)7^6^KR#uG+rt_#!?L23@(0sO^${5+p>>x+taj8s14sd5UHz)Duo201xC8{Ppb?A"
    "hirA2yy@LH`k^|EJFEVFwS^=PC~cyPE$&8I2|k~5CB~iJmM`L_$hrd#S$wCwN3edA+Q^B>o0cF?Z9V($Y@GEU(OF+VX`{u)&k)ae"
    "4okMIF88y2;J=4_wH0Q~#0WsmFLRt=bs|}P6U81`)xNdc#q{*}xcO#`JlFmx*Qr*n*Qz3&sx>j8d?lkLk%oU?`e7b69puir=3giz"
    "LudHiiq4-){UVnca<kSv?zNpWL=~LfEqb)wR*%L2stpRTBrLvsY*EL~pwK-FRl%<vnzM0QR?G4RQ^hHq=QZO_SMJAtwpXeYwjm1o"
    "n+RC>N%E$3EV9{$yt{(&N`HG8CEq!wwt{HY?2LLK5*B_JwWTiH37E*^sF0Bx-lfd7xSZ9<nOF#hhMd5eH*I@@=~bfXg&1jn8CIK9"
    "am=OEHC#i-oQtu2#OIil2N-ogjqI8|mby)`V*8g~Hz)Wt_>r%vFCi5--`E{+2^>P2Z>3MK*<jQnW^AO#>1*|d>dVGX8Vqiw`gahz"
    "2xwoja#Vdz7kBXIJ6TtX<^wAuNsZstO@NIlEs-aEFPmJj`ahWVDvxE$Pu#niLC(yI%eJGff2VTg_%9lP7L;y5kXSAxGgNHECN078"
    "d@4StW-cqd_;F7^mtnEPu$8MWL@2y_;<nO!U>O-Ffz)fq45T%=-X_c>u%?;+yE6p;7_Dt3J_B0DntKA6C}o3bD4`^*ymo(5cl1%j"
    "$VR_)^^cEuDttll3<G1Hd^=fC@auXFJV1r~#yjc|4J^uSsa9?EBNYXZ)4o58PdS?vN{_&545QDT&dQ1<|3T6&GN?<%5SnBSDjw0@"
    "ckFlzqf~y?dJJv-Fm>O*3!pz)_rg2>utm8`JEW*usSAp2TJT%@zQL7a(B4wQUZ#cyrC?Ql51#cD2hb`XHuBw63e-Mzi;nSN^tfy^"
    "36c~_GFxy=ze;l^XjKMi4R;W+DzZ<GLu1dASHA=7S#c(p^s)cIKz#@%imL6E>j)wXi*8A`<J$q-TvS&`H3%3@5bI;ydjQKA;ITmJ"
    "!m!~Gr)A|WQB7kuJ#ovPZF<GokPnNSr6;ayr|mCP98Efs?Ph7WR`Pxe$!5xpLMbOOQlUMZhDxDDdQ0fjzZev9@zl(hG@Xoa#!v6K"
    "u3m~l0j8EHp-6H1c2F=Qsw|Te0sPXQ5gkCd){C%a2Vld<^Hu6g9lZg1QV|?lw834Fdi9(cK1&k}XEGWu7Ur|1&8Xt@Np#iNCB*uX"
    "L2zR{OPl{_rH~SyBbR>3tD9azFNM=#=8X7iQMxw%7`Gy6e5e}mV0+{Yx#`|2lq3Sii%^O2|0>~B3I|XpF45`_1RkK-?3WH6yA=?~"
    "#ac4cq|?_!5bIMH{xXvxLf&QWxpj~P+;>4AH72O6JUuMy{EP}BeDjyBfFt0q-nQ)HC|144p<9YhD);=HI^z6M;Kf&3xABK>Mwn2r"
    "o<5Sg$v{?_0hb(~W!FI@BzMI}mjSz(W5vf^@P&JuVNa3(O#!Eiw0|7;5m7Qq?d1kuH*e7;B1>k^ABmRPl0C!<eL6){L*3$L{Rc8t"
    "->F8C18lWblme^DvFxi`@x)x=W%K@uy*bnC7_1>wHLYp9*{0-7-IN#4i3_miuGP6W9&&C(NeJ4u<vq+A6ogLLzM5fjYW^CKVZvyr"
    "Ox@tQUcIzin*`!!A3P{5H&qA4<?BY_&_9w=*Mi5zo`6N;1^HxVzi0M?5hXt0x}VN&A-wgdV@?{ZrZ7iP-JTZ-{fi0L?jk`@*OQZ@"
    "9x0M_6&4#&?-M0BF507Ibs#lz^4k|h-Qh|&0f{t&kN{ldfiB*V{e8I8`r0k-eS64%SxoKd1z4Vh-=RY)24=4|tZmdVh}JZVLe6(;"
    "`<15%V7>_uGCn51Q7I9sZ4amO=yoP8Df<LKdbTiHBxmKlOIANDU*@oQ@$!k|5pWt`_Cq3&LO;@5Y^ilKRPscID-^qv?k}CX8f~Ha"
    "5MQif0^tSf^cuoYHFWf?S=Y;giN?yWqL+b{Fq(|6wl2OAp@p<gv>4^zU%+LZ8}-sa-(wM0#VGYpteg}@JmoV!cEVRPeefmOE47YY"
    "C#nF}k}6^@){ey%?cc}zrQ&9F7SOJ8UREil9f8)+bhEUrsiC+-Z~Q<sL>Ld`F*q{c$t&2g;^(OnG>1*1npSuS7OjFb12)13)|6JB"
    "PY7IA6_4ct$3>*7bU&>=XKtiK$5z&S9w63F!CkM5Et0Yg0^ZsuC9x-lx`*?7QR~>fSND>YHXi=jTBZ`608~M@{GiTVIU-UzJ*@Kn"
    "sJ3{+%lxACkC=n31m)du@vBZ1d_T({pkKgag=&WCIjk9_f;?8kg+)s(c(2+&8O0FVQ42wYa!GdI9%0Lm)|Ub)T?c*z`V0qnTjC&|"
    "yY(|)Tlz#O^R2R9%mjPh*}oBa7lVQhd?BA%To?6b2fN*Zt8ZtbH$3|MR>-?ycA30RT#Z}_&ZEJ)WqLsjn(GRBd=Hse4IiY#jRv9T"
    "+Nz$XMt5fQ@5Je7F(6eMK4QK6b05o<g-31jIl*svEw~P}mu$>p1-`@z|K?@z*_Ox&48EhHT&J|)w~~mRC8=|DDe!BtO!xL;t91%p"
    "5Oa2BgTwq@4TLAd#Ll<N978BHzUo|M<`6$B?6ru5vf3`zAQCJCx$YSe=e*d1+;14bJ(ewR_QlmWZ6PR)v(8chz?3W6+jYM0_2LVZ"
    "x4Ste!o>@=Ys2dTQJir7W?6n3zvkCVI@{9pVT8Sl;G)Zz+{@uoGhhy2^yK#njo-Ph%pp+Sgw!Q3UlP%)Y=n$b3BaH-qHgn+{cb=?"
    "WDz~<**Ux1^M+T#VNSC%29Q|@yn>G9sgkTd#IR};GD@@wBh#MG!O&3{q95CjZP~j(dIBT$tr)4ZqdK4X>l32n&PQS)Y{)hpb3PA7"
    ")jGOiQ2r{N>=ZO~K@*18NPVG8VtkFIa#N!5t_}(ej~aXPkQMUvhW~(rF1-yM$+i>cszc04X`8#Gd0O1Kka{M`P%nX*`oTFn{Cbq}"
    "LthdoF3_EhlHyd*h;o=DWHSBL>o-Nzyv&IWzZpB69QI<o5ksEH8Yp~{93{N+Y!CPJam>D7LG<>&Vo8okaS)S*57So<F=v7wYm{<&"
    "lJgg!{Okwnk0@kCmrmJlf`x=q3@0C$KI#Oz#0u%xO`tl|`lh)g`P9~KSZ&pDRm+051Ktup#1+rPzSws+g#2O9`OF>lJl|afPYqTF"
    "8SrL-Ik}B>ukslIUlgHZH=}FS=bb3_?5m?mhT&~RrojsaXxE*64<K{HLFo-NY^3i<s(wS4rQA2s64kf1Z8f8Mq~Y73RS-q`?`z#!"
    "qKrl7x=~jQOD0i5ypTmL@_NHiDNdrm?_PFGK>wX_Y5ydTZ8G_k{}5i%+~Qpq5!K-5$C%e*_X2=m6J3Jp4d3+Sy00Wim!WD6#I%Mc"
    "3l8*}AdKycGuo!xXU7X$8fDhyFCRcmD!-&ioKEB_vInb4b;>5<QTpu<dH6mFhyV&{Cpw7r!IrGpGzeIt4LKyL2qhrY#7L7oD-b~Z"
    "Y88}!M@|}&Fa9Xv-o6ubVY6(o&4i2K@pAYIcdBag9T4U!Lh;mJAWYg5L$Pd!cgez$;Mb<E(HA3`QXy>UEo|>_MLnbljzMTb7rBxf"
    "W)(mf{hy_q<?!$%PMKG#)%tC$@e?8h3+WLbTwW#tPvi|RmHNcD<nplgET~6P3=+kGoD_+Ikz1YuI%-zVK$d#tO%NzAW~YA!2<hy8"
    "Vt>||<-rqOopF|0z91(>6K2spIDK-+S$u#=4aJ+h2DbkS+*K?A*{lP^1^%0C*)Lb6H8l_M+ye+-byq$wP3ZA>!3>hbNk&^vP+B?V"
    "#_abMVoCNBsQe;?(o$g^O4H1<+?u&UO3LPp=ZKJqTF}_{PRy^$X;2IQL<z`1WXBg;i$Fv4h)dYF{ACRcoNUOv28g!JZsaHc;zh$S"
    "DMu|kD;2@qGiIJYG@^Oug*d$Z>E3{_#8&69?M!_F7P}y~0o}vnpQsYsOb2AblEzQlU3tTBPffhbA&&cyY3<xGNoTfYzQP}@c`oyD"
    "f++gwilVyizLdWlKh6m_6n~=<8r=Y8sliTcOAGxyfVGm-dS)#`i0n)W-*nh7iYIrWMR)e8$SK>D66C%#*2&4Dh1W)0^op4Bi?sEu"
    "`HIu8NJoL0(?G1i=~d*jOh>~cc~CgJ&tN}Z@RwAm;F-+v86uCD8b+wPUw6tYd-z&Dg*Lbn$$w7ukwf!SV?%!x-T^tA_Ek=itl4}P"
    "1C@iZ3#R@ESeL3dQxrF=Pn_Y)Tl&Zg)`=q9D;TRoO*~(y^2<kRj$XuNkm&nfJ=RyLo|TqA-3{<9cFH)3vR>l=eLgjbrP);#F;?(z"
    "Y0wpO?LSH45^lLJxX-E?O+>%IX+)Waw`%5U4q2iVYVsW+-ND8a&Toq+qA-wjGif{KPbL`?t0*!x#?I7-M@fBt*JHj_J>l2uY`VV)"
    "FF64W!t>uDhJl2C7(ZZ#%%u17ZZ9HcP>JUVz3|(@)!u!k|M=vIKOT;8!V(kJ{w>+6<0#jzJ)PzQh0>H$N+d@;*k$uxnxMgyA!j`+"
    "27KY@>4HKzn#_p>kFl)|b|PW1@Qv2>RbKdDW?rqJZO<jw9WqYxs>SW+(f`cjY>J70I^qSlk3cg%d7Yv1h*`a3NwE;&IZ*ucpfw-T"
    "gaAPGufh%I)DR3GqQf^P2EggW+JCZ9fKaEUHC@wd@!iqd1fp+nWBR{GNiXI{ruCsKpSGxH^suVe!##c0+eoi7_>C}VHKpDv$Q#ru"
    "7yifS%v|#G&z!I<95(1YNJKR&Pm-m|;`IM)O~RJmUoDl>xFzo_2s7ln+%#nPku!N(;5||$^)%WQwrUbhv!|qGpF#5CXlIVcdP{HK"
    "A@kslx|Cgm!5gGYuqHJX2qXYMd97*i^}iZUZ>-~XUuJrF5V$@G`S8^pylN93W+c;v@WrOiu6xFHf~dyil{q~8vdV=u*gq82DOh}y"
    "H|55zjsSyUXY>dg#J5&3lq9O$^`@O&1W4I+0Wp&iDj1psJvuf0A@uN{21=pz0wOu83U<Z&k619l7kr61W^X~vOeTWm!&Q5fj3pR&"
    "UGE3zr6;D~25^^&&1??_gNLLKrlG48{O+nW(J&5_EFt(c1bnDVKKCX`WBp#F8@;7?IGnD*0TCkZg&>>wwiak$LZTmL?Em6Rc8>>q"
    "AV}3)AL6;AlE>!OY%krp_v5~ywm~=QXPkE&|HS<AB=uahFUDC94G=)sL0VTrIpQy^=oH`+=6<lA9xmc=#!NUHN@Ok+ZqqfHvtCsA"
    "gn^%!|E!137`{{s(XKv91Vx{8MNt{+c~@%qC$dJ0$_X*m4G(>RInTkws#4@f&CIup^OmWOJ`*jAg69bb_YHmM^64x%o+1qQ6>kB+"
    "CIkhY2l8{nEXjB3lE6`X*{+3K&mxV4seyR?V(;X^*UIRJH*}GEFU*m@kGAux=F#Pg^a8O2V${lCT+S4qokz(7!*forW|jL4)$;|E"
    "Y(-k5;6#8)rl<kK=dF%P?PAC)b6k}GB=Kyf_OK0Ms*q$C=~7$sUd@2H#=Oa=8jM4LA%nnKlZUU)m<eTiZG7&mbF#$WcdhhH9mT+R"
    "ed>8c_MWr%7KYed(sy<i_!|?F1#hSiRw944_t7X+r@P5aVWbhGO!OeW!b<aE3A1tbq8)U4>8D>#^GrsmTs)C!YMVSd>Mv9h+(Okj"
    "@(G_=;S}qS=-E<&+NS|`3j7`;4gIq?I6b=<V56n(p5CWO(~-C@l&5CP`f>xW*ktMZ^<y#wq?=@+5vC_}>M-U`^k;t`82{#}1TjD0"
    "ryMZVgjq_?QvgE*NbD(2=Wf|ZRcaei<nHn0H_X*!(^%Y?v04dxPWBlINS5$S2k3}vuU|;}wPSVW31Y$w80B3p$3xX$Of&thN5$+m"
    "WZ1sKmja679e91}&6E88L^c&}ayg5dcC+0dZPH1yj>@qOa<)j!lq7Rnl+Z>KaF~5B@~F90uE%$$b~Nu)wT+B8f~H<K69#3C=ah#6"
    "kJg^vH({H!iBE^Iu4Pg%{-|%4ZPq_Hu(xCk@qOB}GY8vJ#fN>(InzGDw+1LUBWG9(-|_T2qSLqc7`l=4N!dw3K6$1kVq(e(z@v{A"
    "aveq`Q8z*%!ehn8>^EisX*BstiTv^69zu%g*tO)mz~~ho<@Q%teZJ04#t+|&U?Vw@s1_dkg%q8xO4MT_HE8dCPT*16l}V}U)yr$k"
    "c-MvIaiVlL6e|4Ka~(vo63mbM<z2zw9xS3OlvnWB-#meLpJB>-<h!vKX;P_c^iN8v-|rwVoBQ%AX7e_`sC)L^N+=CKly95x7RbOo"
    "v%l4b_Ch#3VM@xNmU`BbU}*3b_KxDpx-4@_jk%X<)gIih3B`HIXV|gSwgznIr=-c6<4r~XHRp)Xo4dmDs0IMwdq)05$jqBZqQj1H"
    "KntukgO*lA>+6rmYdOaw`Ex{^jpR-iNdXik4RwZmgvVRG`9QZH<PZF@&_o}xR*V$<_4N#Rlj@2GphOTen(A$Ho!j&5MhdH%B)ACw"
    "sqe^iV)fcldOy-MPFPLwwXkfA72xENQFtmO_C;^&?`m@uM!~~+k-?<WSLMPvpN-89uoBu;C@&Mo5cnM1i)MUtAq*VUtNg`1?Hu)M"
    "pm^*ssP0lH^X?l6x}QuU>k9q6pNjthcQCec6D?MGq!tqr*hLI+EXTtL{1udcSsXfK!tj+?95!IeXh1L&K;G%LZMpTl{0~!J34^)l"
    "WWNh5c1|-rA_jSfHU<zpNI>ZIw%O3ej=E0hKu>DvI5)~WJ7iZQ+IY0_=^5cg|Fp50phc^tyMsWl7^rW@_?&CWrU4M^0UzmF0NhCl"
    "w447*1O>qA)`xj&OhC}Fl$db~`t-m1QeK=pEtCQ2K^Cb@dEfqctPv`4CpxhTmQR|=x{kgVkkWSZ?7*IdIPy{hK5l0+l<M~H7N!%U"
    "2!?eD9H@@{%vS|+n<jwi?}%Z*cLQzu;*pO!rf}RHKOd}c%jv7>I?`AGqDM+g>u=1f<Q9Co{#SKb`AMOG!Bi%v%H+#w9Ye?f;2!j3"
    "3Q@_K9uzTrK?XpdpC@-Z{$;S{K=tG2M#IP~W0-WEisB~X8L&~t&@OeWT5{0%qS*K?!sEdY*ZhnrVfwMj!;pXFP@t;2D!ll#5y#FM"
    "{E)FedC11)akebDb@DNk6d}Z}Zh2sAo;v4AAHfJm8*vf!_!QbMp-&bwZjknvN&a?*bXSyH7!#fc7VBN2Sj5Meyd6bS3jL)Rr;tN0"
    "3>NqqUK8r~pQ;hSap)#}sTIL+5oJxbl`99P03?jk-Y77=VT_QHpyA8Ov?cKpQ<<=b)tg08jiLZUmt;H44ZI$xRlj6B6?h^iEucI8"
    "LfQkcy6}AG^B?<3(e=N{ZOqS@XutayT&~mp4J70Z;gk)0x4qEWOv$~>Sy!;S*7p7A#M3`A1h2-y@fIlSww%51VDiaz6KA}U5)~-K"
    "*=<DfmsOSGS*tg@`-bmdkuONf3(jQ*Cpfc%U(8KD+H2{`o{?Xs%eKc*{wik@8831s#3QU7D76-&yAm~-pOfcEQ+*8W;acP=XaRe|"
    "F~fI}ZZZKHh-8DQ3D;<-V&E_#t_369<&zKSS!j}&+<w!@GVYTE+QzMK95GzE=JuzS<3%WZgGU(bJ~|ZXmLA#-65ZH&0R+hh+>xvk"
    "CHrldQ`HPZ-r$><4%%S*Rz8o&i+INYo9iYDVW*@_d%Eb7%RVUvtA|yfhX6`a+-3r_`vj$RlzvFmCrcxAk#y90u9#VQYX>>p-skxE"
    "E){_K!IO!k13XxUw}ngv=vMR{yifMhHxM}eJXRHpL*~~o;rbAs!KUnB&m`QZEi~P})gY&u0iP=DCU|_K<Z_=qr+^-u)RMgA%0@I*"
    "z?_o1z?+5P-|KT8_jm5LXII$|2GQXmjU$KZ#J$U9o;{{&_$}0>Zs-&W2{aYR=C#eghU+}q%Hd+6sbzeQWf%$;zI|mRfT6%%s?76t"
    "UD@pXLCIsY#}#xgMwJIM|Arg)*Ca@JtFvFfclblfCygmw41|cX@ZRw@^Iz8)ISN8`Q7-?lVHi)vyQ+Rt_L3Mzf~ySpzEphV^mIaz"
    ")ev#`aRIvjckle#3!_|bc@>O#Eu08hGCN41h>e<XgvE(>bD6jbF={*Z{;N2vUx$yCZL>~)@g0y=<_JcL#-C4+`2<ClYKug<8C3m|"
    "L;B<L0mNI-pc$r>V}{SxwmcDF`W(__(*lEzZ4J2J5L4z_dOGb;-LAvG`IBg1S&;%T7ctZdPFHYuI*#HqJcc-sNJZ~WCAX;8k~yhm"
    "Fq&+7ZYq4=6e_eTZ8BjTu)Bigq0D%EfU#X;1ivFcG!!(XRD25U6@e95B>pJRpeziJhB(x?zVA9TbbdI!tls_1m9H?%^EP5UHkk0F"
    "KYbwnvk5f`BCqx4o#7xOE`+1YXW#4kRr1l(#bxbG0XhoKJY|0gWL^AkA=_m4sFu33l!jW-xime5TH;Oa<cV}t2nH$)Vi?-xL>#m%"
    "i`oblS+4I}UNkJ5Y1E9l1j8}uI({m#<pN~Id^@`*V)YqpoX`5Tpv)%NaRf!pE_zja#WQ*$XZ&Bf8D?;zU5S?Bc)6wJm`(F1ZFe`7"
    "3h}w;#12IKnx<kP<b2c5_nVWye}#BeQu9=TXV(de+QoyIzF`lt+2dPZ=e8|00W@&Z-tX2ecoZBR_M@hOA#B39W9XcMh`T!IvMT6}"
    "p2Jy_Pj3Oi^4%)s>aIe>MWivPpX>r=d!STwshuyCo<13e^OagaFdN7bi?S)G1SienK*P=L?-@-oRo}sOO;I&Q+x4Zn7!yliw3Nlr"
    "9fNPtK$iqRuS`F_I(3E`=bjWatkH?1dl$Rbijnd6&G7<r;r@#;5bxb%z~r_dci-jr%ua;XxdoR~^-0R}*}0&N1JZ+FQu%mey^}m~"
    "eL@ZH0u*%DOH-BWf-i$*&UxMJLlr@_e+C-B?!V}i!z_lwrk%<?)^+VSc<iVOvg-fXFj0g&urr7tK1j0E99A3Yy#H(7m0aKl8t&n~"
    "s`)Th;r)LzjHb<*7+mM%Kcy0c1XSGcU%(5g*9hu>6H=+YS_2Zwra-T`VFf=4hD+Oj`(oe<3%MA9kSY}F%v)y0B^%rXK%CZAcC+3I"
    "A~^sPt_y$}Qt?=*G6Hz#w_sOPyytS;a2j815R*{io5%)yCk#h+S6d|O1-pEbkNrt=-FiI*_recd1nWSp{<uO0)T9!Mgr;@RxFL0{"
    "$4%I3@TnLUCuu-Ac8L+sC06k3s~){b={^|;hXUFZW!3bm*I)O?0kGu4`d3fO*TJlOcN7v&zU4G(#v0#(Gq{I1>it(RER?$UdF>50"
    "n1r61*gko$-0^TuSDj*pdIW`!1gOFg`AbqZ07RBB8%JZdTVtmm)&xqSF!g)IXwt&9Bp436eh98lWt|?Qo_JQSXIsu1@bA-GFB%-G"
    "%+r|ALYOZr5@{}_+I9p;UM8C6H`SG%L8{!9Rw#!!3f4Fgh&&yf`mV(Y3oti<Pd(qrz54;VJ0i=|w%|?ZVP}E#5+}<1P}%T;5_tdE"
    "!>}^)1RHlnOVwO~T~mv{vcDWUphE6O_f6fBgs_B5^sPGLNRh{5=^so$uXGXlvO*}v4Qzmof=DJ70C9_#p0^w26z8i*G42!tb=vND"
    "=e=%SGq0gAAxU8K(O^HH%wDRgu5DI%ScXQ}QGcCw;EDZy1s|fENSq_vM<B>Q050lhezZe7u`+_Q^|Mq|mWUo68y;<mC$Hl_j0*4;"
    "ZvHQy_M4AhVYQ~uP(qN;#sf{HuRKmquZzV^xZvA50$6VoT)^LAsq8E62Amv%1182r|BNKvnG8X(RgKpj6IF}0T&3mkm&?E{UkO+@"
    "X^a6>%>NjP1>t&Y#q3X%mGiUz(1(-mB@lmk30_AQ&!`m#NAnerc^=_<Pl8p!wUxm#hO@LJzG#tx6D8myT@kH@<Ofb;jqRN?UuRag"
    "2Gg*=`T;b_1J1Hhywstxs6udkN!B=Dor*%S2e(6P1L%(I@Zbpwo!;wwB2K*J-YZ)Ol?_y$$~(`jpnvg%Kmm6~ig<hB>V59qNzxpY"
    "$1RkroHzGbO6z}3lL;n{rkK%hrrnCpso!U9TS680Mm;Hmu;Uoz7{V%Y3Uj+;VKW}*gy>_n8??uhvah3R<E+$0^KtNB;VQl#&x@Vy"
    "YDrxMtHD*;ojBL%W3hd<b|EcsfRaFNxkatIvvIC5uWf=~XX!f~h)&pfN!_glN_IWXj~iOMke~Dt=>hnW_z&^=w<d-Z+V9QlbnUsX"
    "t@nJy!BQRxlz%Ud5I>39J%Wd$uYr?@MoKex_Jxq>Gn57j_J26WAF+*d-+eA?(9AD@#*TnkIP+HKm0ap20b^AwcxNM9eU-Ah37uPy"
    "GAmA6&tCXN&WFMk9O>gF@Y5JWXm#VW&Qh3LmW}nd8J3!MngUtj@+^fi!Rgj)t|w$vLUOq#RH==sWB48b4kjCwU}~&1lK!?YvPT*)"
    "JUD~A!OI*<K@h;_s?boI*>@~0EPPPp1bF4(UP#|>cSxyLrZi8Yp_q9A>fM)T3{u|^)45%<W2xgo)EF^5{GwmBGS@p>yclw5=*nNM"
    "DMn`!=sfjzC<F_v0f=@$qxq+Be}@G{^6`Q;TGyPJNAT0wqWAhPH^HNmCPehWAS&5<o|Y($Cz|RvxMTSOvL8%q)M+P0Rp`PaGEcl-"
    "Cy=rCXwoGeNcPD#)A3!sXVWJ7xuiq4rluD7dn26iq9~Q*MV%DgYuSFq3h~KV&<m*Rldpa>S}J;#FrV5^#uN5lJdv}7FYDaP?<CEf"
    "M$vFAn;X$EA~afM%n1dWGXetB7q6p02l)Qg*~;rrtgU5_HhEP}YZSrtQ^2CLI2Vipn}gMzSrt5oBq24ruG%HsAhCMrkg~}oT#2CU"
    "!4Y1HSW9;Kb2oQi-a=)LqnOSu{brk-&(U)eX|#c2zl?{X!A1WM@f#^m+HaP@+-y2vU-zF4W<P?1&U$EHqx`YNem#xUbjF4|1Y|uP"
    ")mIp?w8GSrM3(=tkm8J5{cfqQS*v#ZT2`*d^C7c0$?v$fEV_fO{>78snvr7!;>S^2Be9{hK|2jypS7R5YPGeoZIF{URSjyJ(5ANM"
    "Kv7HET}@M1mTilM-SX9w5;5|}VIuxY#F504*;rR=iKOqN-6`WtX&5ghgNe^v@+yHi=Tusy5aM;)E(U9d<GGZpCc`iT!U@o|EE*<@"
    "Ks}2zH+}QB6m4LhJqtq53o$}AVP6{{{fh@jy;JC=Q3oEu2-3C6KY<yTOynp}@>s8QC=lX#)MN}CF9Avp+S<j>Yb6>WFQ`KpnP7Rq"
    "D4;2{i6sl<?k2G=@*_|Fw;PYf@(KgZCs)!7d<}{7ZuLwHrES(jZ%DH5E55jggnJ@FF#V5CeW4mO=qA0t*O%*8J$|c)gPH6W)%Dz#"
    "{KdLfjI_ym?FR3<G74PEP>Op3;P+WZdI2w51ypJdC9bCTf*Tp9>l%lgWkGG1`lwBIZ0w;-Iu6T^pPnT5w1`-8BqdB+1X8G+ciMiR"
    "&1*tk#>}{tlR!66JShYNMVKN6vJw}JH$&howAdj8;6%2Bs^XFQ|4y~wAd%_ZE{+D2F|p7VTfQ+Cm2A7-L|7M4FjRc^p#iu!k5@&V"
    "7sL)v8Y}_$ex0<okY)U{-z-|7-rgv;4}-Az*z_oLeIlT)GfXt}`>u>z<5L*zk}xH)<B1T}JXT-xkUh(USxl%5D{Goz%aCuTt(})L"
    ");o@(tX`VFq-FbWFPY-Q{EmrkLFCe?0_2Gswo-Fog)r~J1S6j|UeHz;PXQ{PMGpM}Z+i0W=1x8Pyfuy3$G@Y|3ImgW@!7kz0T_|E"
    "HE&zO@^(Tj{+6-9n2~L`gqIa={cIDu`u;uKx`hdC!t=JQP|+1gH*I168zD!Ah~W{rm|cy!qJtBYA+5<<q|NgqxJ97iUH57Ep8i8v"
    "BR$!Z=KvR{3$Y>Ih=WGeGBQggxetg@8pPd%#CJZ-2<67kVrN7TJn7NX5N8gnjHj#6-wu}X0OZ#yb!a0Y6~nr2Q|Yc>vqV*Xql9!z"
    "hAHDsqaoe(%07yGe-!u+H^NB)<}kHc++)bcYZI<%k@=<v*u+4PuwT{4Yi9J(aNj~XiPXB(5hjCD(0B3z91jrfta8^O_PM`(0{W=4"
    "u=PoT#UPq&<6WBGWDPfSPZXVsU*JF1FYup`S_vP%xE?pi<4M;kwk7majG4~lDXboNEB=M}e$Wf|@ILK-5yC2Lx<|I!e#E*=*wVHJ"
    "<unn2M9Hkv-V6>ers%M%=bQ~b$pL5Ral#;#qlUASQcOG>)6FoV-vMHEy4-0U5pKs9D!yjSpk+0PZau|4av2%y-n-?H{cCaATZfAt"
    "{1aG=T0E<n1=;{8GT8#J;~~M%;U-?@*$m;BN$1;?18^sYsXwbGGO~AkcD-8*x(aI_Yd++Zmaj#Zev%oqm)K^}-C3^*aLhjjZLxxk"
    "56vVpv#!LV#6z*gMHQJoNgcH#!<eD1&T}-z<-SMew|8)XG)bvU-ZEdRQ*fX>-Nvte45A47Y;hEQkHR^w%}oe<=v5$ubhjJk_#=3V"
    "&qY5bN5}yj*z{$mSf)Y>3T@n2|0}3BAQ`I256qR#?`7&hTM0!sW;MLg&T;^vx$pRz;`(e?d>b|@?I!ynNng&8YdtefdKW23;c_qj"
    "?qD9Nzb9dZ2GCZ1wF1oza%`|}j}fC{0D7gpuAz^G5s3uC+>epAslLlmC#i!GLEkd`S`I%_aS<f+3Y>!ldN|~&fX1@%Xulre8YzY>"
    "%@qXsMdThmS2kMBn)2ht{T_Z<U>=V2a=$vhz~;L#PAV0yZNI9Dx9;D|FQdW$SXhde%Ye`q!WhKn7$pmd_cWWHAMZO>nU+}}&0nbI"
    "$j~Op#`gbNaEXx2vfe6^8{wN8;NSA^1N|L{6Lk<hkW+T9;t^UH5&*P1d{1uX8yE2m#@~6vaV2{UH|Sl0NE-as*6ObFGw%BMgf`po"
    "<6Zq0xx@&wR{eA9-j&cqdJ-?OVD7eo;rP<%IC}QA)tb(m`r~pl<>B%z*v_`}&;e$C1Zb=w#sp#yY*;vP8HP8ol@d6apZ3B9Ja>5t"
    "W6i1s=<^mjij~G5#Jf<8ow)Z^=e2m5LcsiJV8i);iT|dy8WZEUyA>mNApDw;^;|V)o_J_}-oJ=VE+g#F7?e>kl}7}Mzf5*7>-U9W"
    "n*tGq`bp&_OQ(bq%V0%;bxc4AzYvsS#un2e3#>_)9JY&WAXsggYlhVLX8}L>vD&so0x_g^0KA1gEsOV`z$MBsewInL-^TK-cpRwv"
    "6jvIVGnZQ>v*tYugmzxiskN2=G*%LmtF@0;kF(63P`Y0JYBd`@nQe>Si{XhYVU!L8<EM^90MG(bfwIWiXo916SB88@*D0@WMW>63"
    "xX%ZP_T7Kao@-6e`F0{%h@{MRhX4h1+z`mIkr1Z3m~PtxSI{|=rX+#zKj?{daDO#`E{m*O7iJFa_3J4@4<eC#T&kt_0dyR)4*!T+"
    "K*w(-_dmqQRHFWwlP_3A=4{y*M7t_z@LIG}cSFe254s~fTHA`aW#>9_$G;JTbDDS7hzYk$gQP7?-x~N!RB26W`fA(z3mG?zD%`~n"
    "*$nq{v4w}_`RPv;0m6}`*2(6V%rsIAu>6pooSWQGKq5KxW}Z{Yob8g)kZC&?()5K4O!ls%|4?lBztOPWxIvFyt({=eD}6|@qEqu5"
    "HkCr&{jeLs2ld&Z{mte6r`ZtEmTne>=q|vpOaG_|kWyM#U7$S<sA#G%Is<94<MBuWkEGQ7|K&P?0vV#F=Q)AfC=K{>-M=f^q4N6l"
    "EI<H8`p-d(Y)npj$DN|L@A4;$)O^KBvJqMU`&@Z)L}C)0nPM0?DC&}<%ITs>@4_bN_UZ{+1Gu)qVz-7aMN~^7EasJB8!zEnF#I57"
    "t;%K?#O=uyALbgrKAS8kZ9E!ER5y4}Hi~WGa1!c`i$wC^4O<ls_IYOR_v1I~`E3C{$sIwxpfxk#S;He_I-}0J*nUD5hfw^gc77mM"
    "Dsw&($YI#{0P6WCi<EzM6p!ub3mg~GqU(mso+sF#_O%0z^=4l|fXxQ^){%goLL3))a&j}$t_hlIcsj1l_g<BQkrZbBxk8^a$S8&i"
    "H9DUw>(<27S9wBV19n!-&CN;yBlUg%J1qs*a9z-;v>po`66~>vs|#6S4oce%!pw{@XoWkWD*T*|5T1Iu_M2fqAVG(jV1D26Qbg@p"
    "<k0#7D7yX^`&TA9{N<$C{Pn;~sC<E$z0341f;4*LEYj~0?3k%;qtaCW0^!AL^te`qkc0!o;BCryc41I&I7;xz(Do=OLN752Yb$&e"
    "&ExlfL8L||r8u6^o`k6A*tMB@b}$*G`zPs|9*#7cud7L5SSMvuN(E%}|AXW+qT+-E#4+-+`_2)lT~rzD>atSL1;&)B><;bB)1g$i"
    ";qhv;u0a(dyB9)Jk^FyD3DZNF2h^_HEI=z>nOb~2WE6jFyBi6^b+cd&e(f+l4vB5`1lr_Zz^{cvbb54NaTMFTq;wOiXicj)eQF!|"
    "nw9?Kz148QgEBead@!a9LrvbT6zdI;;?V&WWi6`rZWe0p?FoS7I&yc6LZhdR=Ol&uuEe_=3Du8I;@ZA5zYakUiVJzQ7tk$ae<u12"
    "RwVsqwhRt&G6c*w7MgkeoV~z#p-(Cg4m??lg|nUObfa&(gyeJ{F1-z{I3xuW5i#}iibxCZ3+rzZkCo8X`mKFpjReu0t2v-C(y3&="
    "SJlMHqll}61`oxu-A48Pn%<<s68FlTS}pMjrLBj?zNU8;P+c&*7#;x;9$&xWWChl;j9pi_2vUGkGol-_bO+_@>Rqov1V5wkJWp7y"
    "_#LI|UPWyAO)yM}0f~-t++ZTJw_O*lpQUS%ToF>D8rlk@2Q@k8TPdZr{>oBx3f<x<dr04kN>HvexTC%;*_)RyOxDVJs*X>UljN*3"
    "z^>_5DsWSAtvdZH$YA1$VA4#h_<APpfOBp}NW=jk0B!PmW)F+DIrmUYu0KTF^koMsJKR7he0q=o{)yo_E(uf?NE5)Knw#yhg4s=l"
    "R-t#5&CJ@D_jguSAgdj1gjrEH9c&O*EDJ!L6SO>$I%vdz96uhtM19cwAU2ad@B|bewPLB*&ZZMW7g38Zqb5b7(pho@%R#bc>(4Vx"
    "`xS#6AVLgiknjD}VV#pj0EW0La_`Edfc!tlpe2fX`xgGh%6>P3k2}G3yM-ZyRa)3q+8!H&)IEUF(aVDBUAXZAIDF1;I^kxN%9ruJ"
    "dstd#yC~aF)2;~<<#6p%?dE$*qV72+9sPAKpil`mLcaa;R>OQjoc+8YZJ7u^ZJmq||97JtUHs$`-C44!#IdaMAg}408_1SZ<^`u2"
    "Wh6Tw5`$d96<xqrzrmll+?iI%r{}kuw?H|l;$9W!5&%n@E!zKbcs0;h-WC;WrVdJ4y)%TRE)Juwqc4a)pTWhFRWt8mU+NJ$*p<(p"
    "!qk>>#xDYhY~2k<h(LVHud{Yh)&W6fVttcoYBgdx;Hag!IDq&YxeDs04|x}|td|tN6Au7uX^91#5GI-|-}>gR&-hIi=KJ^#SvOKJ"
    "71lS3$)#s7nuoOMY9Q<Twq9pzKhPVN-|linXY|KaFfp~WJV7y5xpwoSD-$Mcc(|ir5GY@EQwJ^%o2D*pd;}BnR}q%{1P-4Qf>CPV"
    "94vlTb@e=SIt+%&DfQ&P?X?sC3Vm2u1<h!LRCG%=ro{b02K~|GfP?Oo2mB0j!a?W%$LiB-;zRM__^j=az=AZo8^)0(ig4WjdR7GK"
    "dDdArRq$Jdb!KD$)O(S>)3=jzj=1lh*Td>bTUXT=F}eu}aeJ9-&$+bYkS+k8Z-RK-U%jX{9Lor)$5P!Q*^9GIm-b8T#_q8GFxGph"
    "YzP5^+RCe`FF0>Euyr7>5wE9>L|vR;TNV0Xf#xWYKGhIJ7F}1zxM7rku2Uz|=wm8K`?tZD^Snu|v|!x;t@Dni7)IxD<rNuKy*dsZ"
    "rXW6*59TBsKz`)^c}U_h+Wgp9)l_6Dn+>Lhm2HyhM7J|Ah5A9!?iVV}os1K5(nHgW@Y>fvkG+qcdi#)lxw47qRVO#H=l`G#83Bh?"
    "W^-Sh^QehYyZ+G!@c*bWR{Q;1+Nmt>?xR9vY<9o=ilqS3ZCsuK?Ix6?NwJ4XiDsD`Jb~s`?1sAp;djSL;B&n=vB=ZmVR-1pTA2bN"
    "<E7@Of&$c#@l%AOP)$AbJYVK-VWceiRS#Z-Xekb;K-NulPqP9q3IZV+<j2A|d@ZZ#Xix})6&;Mbf>_FJN|vD_nVt4cXZx7wRm(??"
    "F2u^*4O}Qu4U(&Fk_e=`4VbdOY}}!#YI~LydhEWbPq32vs77H^i52Lx9587P-|QOqA_JF{@z!+tn66@LE-5}TJUZ0-w4h){3qZ0("
    "p+PgF6|e~V<d-#ze)y^SL9;VSEn*XxmVL?%W=3-*ebJFfS{$#i^4Wq@#X0Qr&uj^QKm?=m**V~y5z=MQZ{&X?;V!$J{jq|a>_|9T"
    "r|gVPC}e?dxb-Ln4VypE0Fi5b^9ML@cMK!Up9fS|x?Lcc@CsEpDWlpGgyd_-%w@xWm|#JDBOJU7CCD@zQzV5S4=)IiB8h?5;VCa3"
    "iq6?J#c3cBQfQ#H#a&W#Tge^3R-VYU2C$yE&iqsO4zsqf(rzA(AC-uBZ+}Mq4s|;OWUTPrMWh{wqi+M9ubnoc?&=)$?rqQyawazZ"
    "KuWc&wOPhu^Y-{8W69{SxGSO`_Hm~s4Q>10Jy54Hlt^NPE*%5MVZBg5xaVRbuTR@!z{7glD@$YVr}J!g?~3nJ2!phSlt8Plj+wZ<"
    "1wv}wLQ}A#bMp~nDRhZLXZFUxpPH%myK#FsXq^#QP=maqIgN${Y28ht1sQ4t>mFJ&n8<H9qg_2=uWSt{FE3HDLv1gQ1&QC5#3ws7"
    "{$A9Nm1#9!LG5+!An(}5Oq@wKm~a`5^`oB<w6!1LZ9VAs3kF}DTWFz*7W&YCMz~qGxkmjU70e_eVlmV8h_;kpo9(Xk$b3RMo%5Z~"
    "7jUg#WZks)79XS4n+(qv%JO3I?L}8#C{H1WT2B!`GZ`d877J;4F>3Uc{6d~zeYM?_j3}{&Kmm@9=HdEw-xm6QO9Zo7Ti+by;Z&4w"
    "p(FKU?q^c57lNMwFM>#K3zze3K<%{BxT10b{CAFjcCWU{RlV&%Rf&)on&p{Wz25Eg@^R~)dZxVVhD8ezH3~K{tMf}m*GB_pr#RT<"
    "ZlYk_Si_Qi><Grh%a<=FiM}YCL$=Tq%78UzNqx46Bit%h%_NR{!Rs3*3C%6Fx^Rew^Mf?8Z7u$dB{ZdZAy~yB8H+N1Nb$+21gb-0"
    "nO?W3qQY-O`EQ+!zUnT(yFU&lsLcB@x(d<bZ{=!j4NX<TpnqH&i{e&rC_T5eO}In3Ak<du5G<Q15aA=5p8_Y)C<{|?<%<k|@_+QT"
    "V7ms7raUBt8Nf-`y*b4n#K6K)Lt5DkxCWu#oWlK<a*c{g#GLSw6{B+Qf3f}ZU>jNwSj;0;z~A~PLq|zYf|xXJ0Jm~R1KqMpjhkJ="
    "FUAq%FdxFKn;Pra09V1g&KTkBL;=Yqd={R)CiLc%S=*;9h2G_kqp`zWd49+Sw!|OF)9A7!QK+;xUX5zCx99oX+0trln4%r$H!eFM"
    "(1f#qFMecSpy=E@AiBZ2&en^z$3uv#S+WC$@XA^+(bC9-dfA32-QkgTyUB9<OEb&Gw1k>aUT;iq*7t_IBZ9Lm2-U;GkH6W4unzh~"
    "*ed;)cy0pZA7GOt>#yv`@pKrm&m}rdRJMDy2sSG*rFDu|6s?)i=&1l#1{S6Lzk;RL^tj1W#@ZmSBxVBO2ipb0*N@Z)hx>`jTY)>W"
    "y#SUJLpV8#y69%45y<A=noj78ni2!jt&Q`I@^bA4qcUtTQgSOU8{hA{xFT8|E)`jk4IIj&0y~ra)Ob~!ur6u)Q5kDrc_}Kpcbz3s"
    "g8j7^1r=tF{?r%2mLzvmL<ds2R&Wi`(vSTN+;m+P35P#p?Ah0OeT+GZ*Ltia4Re5Zzp|dZ27*8If1=uaEjM2(=%JEyMl|3004+Ib"
    "wiNRApR&D=R~Rkla%L?{VgPb2kFlZwJ=t@mEO~kMJb)N!>mr0^dDDLsm?4vI$!CK6ZJ2?qdxeIrD&vQUWCepwF<J&gpb2Ble=Ls?"
    "rOR~wo$1?4om7VZS{KJ;-}zWE)p(NLNm%ij5{iU|FjRS1Z-AB~sGw+~YLCUX#e!;oPozT9R(%j<j-mF2%3u@aal(akd`hU!TSle<"
    "UavH1(o6*>{@o=X>#6id^kS&h<X~oKd}{gQMxyC}fg8jR?3TAViAi)zoa(By3Y=7xe<)<FzNBNi+vh_W`J<|dBd6Tp8xu7mHb_?a"
    "98YE+7^^_+;aLc*4<(RZFwi0V*(PiU+v_gB*P0+3!^Opn9g{U{cRSMwU28p(!ejy9jK>m4);T<{xp;Xp%DLDm{uhlND}f~*-kk~="
    "dl`Hoob=znwr-773YLeo_5Lw1<(%*jrR4oOh)MBr_+GUci|Py0>t!cLP8j^ko(u?IRcgooCqVoKSxtw|JFvy=WF5Qkf<c#%cNW`N"
    "Kw&KvrR2_2ARsJQc}4l>VKa530225g%SvleZ{f_|Rgc>SNS>o6E-Qv)Pa{&|G#Z*MFr{NKFHllyg*=?=NqaV>+pu+bJd@1a8Oh~T"
    "k_l@u*dD+-t(O`T%Ze$8eVUe(ho*jW<eT|=2IIK$a-jwEA`{Z>-W|QwM63mDu&hv8;bZ!kU;CsnN#Z%B^~>UbkRJ|Q69IB~QDpVj"
    "v`>Bx^_2eZUZLNPIRb0@!Xd?Ae&@_=FRUNPLVJ0SAL)=%3i<Lsz%<R&a-JvaHrdV>@RRUOvTAAz4$eJtSWe<(H<lzG&wxWKViP&b"
    "Vzot~*2D^tbVxv;))Uev`ETy=VKgx-qikdy`kTYz?|CgO67(F@$gL!&sH)Z)y9$gpT9VtnV`WoI#U+ZWlj@Hb03qt>-u|zp4U;&4"
    "Cxah$`d5+RIoN~UJ?*J-P1t?~EsUgtqxz4+z>PzpM1utOP`3U}E%(HO{7ozl93OYn!SIaKl!l^DwcK?jX+yx9x2dFx<<C-B1TjbA"
    "-G4xj)UfPmW65irNW<Es2L4Fuk`vnrEnlA@Z)?2(F^oLWZh?OrW1Syic=gdf&a0cxFV6Q6Gecu;@x2Q!D!B>aD4K6|^&GwxRKSwf"
    "DOr4~IUpR+dxCT#AdIlJjdYX-nH4rWX2#c8)QbS-$%04yw%qDw0A9?1{iq<G#E(>c?xjl_$JAji<Pek=Jp8$`mi2e2&osz^BI^j)"
    "&obdizd(cDcHEyu-zQSA0|Xff@NUA2F=Ar9HBS{~JsnUl!!1N5sh-cJR{JQrbzM!i5D)1^wgv)(=%}=Tr38LQqJg<S5yh|<=C}@U"
    "7n@<RXa*HV@aLNb03;q;%Av)XyXUhnMI_1gi{eekAYF9Eij=0DFQ*1bN1D+tFv+}m(^K*V%_in>ZG%p3(z04!;90z;{)oI^=3O0T"
    "&s6Dk-Mf5D>3o5MP8)IB@u227V_Krbf6M%4U?AVbG)j^cSi0-2izwgb%z_FRc5A3scf?q)MN9|K>P|Hv0AVU$-4<qGV+vkNg{1CG"
    "Mc2|smCr;mdjd^E$1`Yz7=AUskGn&<XgY<_g2Bp6DiML{9oC2<e77tW>i#$ec?6-wzDLV&o=C!fr%~=?H+cn7-3#68h4^T5Sm|8|"
    ">~!8!{S0&+ZBFlQPTW3MskMGCma+LYbkyoeO<bkkHDvYe)i32tWO++>IlX11J`)6bjR;2@sEQ3zl}Q>_lVN`%^6PtYl&2{*!vtGR"
    "Ow#6T$kq(Lee(L@f+q(FS16Vla-ec1CxTi!^U@3w`?>scF2M>nkC6iTBN_`OYuyCYUKK5GYtXfDa~)*AhD;f7tv5SI)FjA97PusE"
    "7C2)b(Sg+{?oQD=fy~FPQpfiRvF5~?;9AFxS~e4Gqhcqid9^eZzw=0`jzA^2=lz0-cumq!mn#$wqVrN6)ellzSQiB%q$87BK+toV"
    "h{^9Gvzxav)U=S$235hB3U1VsYS<z|4K_Nw&Eik%^B;WB8K6kqP6}E)sBxm(1lzO^-|nN-IBKSUUuS#lxgW#+q4%1+oFLRoOpgzb"
    "%djK28*ZV$TZ5UZkhOeXOX6cY6TU5dEZHMj-I`l2@o{BT?Jegj7j4Y*GC=)<nt2`(q}VZ6#JTeiTI$;{EHYr2sh+3f$fee*PkQ-E"
    "=L=6e+C>~<yX&X{+43L*@JQ9{(6qHOb^t|xT?+|jdt?@YGO|pm*_AZ;3Ix%L7^~a3Hfz~&r!evnLovaci>j&96ZbuH)lN>Q(G29s"
    "?>sKy_FR>f8NrlKj=PLWnmTP<lyxNhBJkH^HZL*{sfP5g&Oa7#PKH%s$&PdoXEU5I&F%O&QCNPlVnSPnnKdrZm2sNqLK4l77T`6t"
    "3KPZ5wlZ5~D2KM3yud@8I7^S@0gDRXR{<j&uG3X5*|gVTTB!qe)m=M8o89?*&ol|r6`z(K*xMi8@!6zr7#xOE`K0CR#qnS4N~Y(P"
    "N1VMxAwhvIIH}z8jQyuw&>exsqv>>!ZZJ@1!H|c7RZjY0xf85?orY*%X)Ymi14QK#yx!137}u9e$G+5F;Fk?VvePF8ywgf@;EfdF"
    "Pd5#UxF5SE!wwBzVRM(^?h&6E4lXkbp3}UTS#}F{%^LJN8u<&S*hC`D{jDxSEc?(D2N*ZyFiJIKptxT0vzbqbUG<};52zJhoAJph"
    "J44^3Uvx#EFjF=QQ#pyKuB-;py>A6MbD?M2ByxEZ+lk0o?>4;vo_@o<+J4$fNM~tpL_P*6p-i7AbYFe-s%B|x(lMcIrjAXs3CAy?"
    "Jf^4v4jUI82~6b>K7)~j9$)`KZDwRP!?8#1WaDE(l%T3Bb5NP<#lABGJnO}qCZV#?GS*&j&t8XAtj^Drl-887zruU1j&4w-r*Qjl"
    "$k%+D9ddH20lGI)AqhF%lK}!GiPmE7Q$r<3nX%hxU^YDH@DV8-1?ypEdKm*1dPd^cXI=BJ!WkDw_>4VW|EJ=NjSuI2KACKmz~roE"
    "L17I;P>yU7fI0}6O#&@m<K1<IOWhbhLHY`=gJi<+4ag=T@>HYm?I*G-;#(H;5I5orP}F!W4rvkY&PyvNZ-t=quL-AaqMcyaU5OU3"
    "lnIOopy0=tLqb#ORNz{&Y5`D}df6syp~~vJWxi9aJ<7U(stO0`s5+Co%km6yWL8f-J)5c=dA3xmX$~RPSUx4_bNtH?H$Xhs^~}db"
    "&~SDhW*n)p>KjJle24XCw^TmK-I33xZ^wsEC%et%4^wjS-pk{bZufO5gHAM*S~PU@PqfwW`-qrs_=&nE`zy|0_&h=^VAe-JYtV%@"
    "vbSWUZADrUTZx>)(~6zuV|g@fb*iqT>-{5@7rJQRj~6_^&QSt`hj$Cr)e@`JVG=fYq3%2y;lptj%o-nP^K=a*DDSPqYWCiFVurml"
    "4tB$p024iF7<CelH}#v0ORp*d5_68U-H1;m9hNb-=GvICleCIrb%Ymc)u>ad4GcpqCa@$_h&BXYgTHtha-7NSQqci{Yd)WTgam8$"
    "wHqDmn3$-8&d|@bEZ1Q%S6u*17@?Zt&QR}VXrVG|0l)=PuMbUW7*{xNE#-L4TDiV;g+3)ew>ag-Gyk-`Pf|K8i*O3@D6dLd=awhR"
    "hn{kE<i+07D+w#k*iA^^%-($_CpY6u3Q&&@mBZCbmmrc4T*NUuA)80hL^GKyY%#|E9^)(<w*ElO3ieLeO|7tbR2&>ql+?TcS0_JH"
    "YT75gw!J}*4$Gs#xzG1HKaOm$Br8pO^F#xG4AidST|Kf(lx|jD`~pZzZ3lnHr*p1UVv^8ZK=KGWn@63QTBKFz4D3-ocRMe8Kb0e9"
    "<{6}3JJE;oeX&0>Ro@EX-D+~VVfB1j;pVF=vZBuVw1CLQ|H(|l4bb(BJH6R|4G%rb$T3fJzk(C6o#Q2&vO+M>=4*)j(}NbrzBiL4"
    "MYlN>nrMhSW;k@xY%x?;RMtKSgrzA>KmC1Y3E2GdvcU)ypy?^>I*N+~5B>Lc;tEk{r%7daJ$z*(Pk`Yq>Z?kz$1P1mgG;sw+fDqt"
    "4=OKfz;Wq#X3n7hPSK<%F7!)Xy}(pV;_@tPI4e0xs?y9O-b@*OFQ<%9d`!9YH3FEjGd)hDm{510;_l>q*)c?pp$8JqYd9jW*72W)"
    "wcc^|q7Pci(6jC&8dHaP(#8p=C#3bAzbX+dcA#r1`9m!MU!E9zo2$R7wt{8kF)Wji)$h-ZCj6oxLSWrqPV&gQr0>RmvG3b<xmeT="
    "jQwna#%)|NVe{omC89S!{#l48?2Xdjlig|nt)X4bhZ^eJ;55bGU>_2Dk-pjC#mj4}is(AA!$TWu;lvi{JFiPU*S_%5F@z>JM@_Mi"
    "_~;C+4b-i~X!3}3>q!30Ra^}iAsp@Me}R82=LkLK(ta@BOHRDT<V%oL)G?xN9OA#QidF&Dwr$rSsHwBMw>&Igd?#B%6qv!CMi7@)"
    "I_jX6#+o>hP`i`X>oodQue9}m|HQ?gHnoNO4NFEWR&xUG|Bc82FAILhb<5Ewv-FS*nOkBvE_r5r8k5G+9W^P8**`Vn(=SSC)DUR+"
    "7>4c}1ayop1s0qx_Ql1smnsyIQI4ecGc*B)bnR(0qo+}BVDE~I4nX1}h9{aoa{jGTFC%PLgzmQ&Y3O{&hyO@kOE^h;dQ;rl$R{d!"
    ")?Goi%#Qt3>1nUpMfR&~Armh54#TW#V<~g8D@L;W<0iQZp%d*Fd8HFw`3Su=9nK(EA7gD=QT+d+u0JSyg{@bGK=UAECErDJ-j`3;"
    "b;FmUT0%og!A0HDvGXl-SDhc0{$Bnx^EJ6?sK!ZDGHl676G7Qrx$4zNAQ9P-kVbR;E1#{l{y@HRcXi{=p5J(U9@dir;3T}i<om<t"
    "++*c3sUE#0RgHG@hkX+ZZ=v*{a^kEuqUa6a-UOp7SR>YZ+qJxirY`LbL#NW{LAvGJ&mvPU+LQ2E^9I*$DWiYneb~&=y*KH3-2!7T"
    "h;(%38jyHZKf=3hOzOSNO^mu1vVkw2qyc4=xY5hrJM*@TML)p$k~_q&_$|RdzlD7&7rHoa){d%FM#tuouAF`Wkjg{ke?e+(h4_w2"
    "3&R^1mhBOFRQ;?fmi!0lf9-#c0(szXO$emdaQJ8gf%^-D`%f84pC(0+nru%_Ux4KpYjQ~Wi0EQ!5WYw;0@=UYVh*)>nK=lLhlGHP"
    "G4}7rvQ*K7+D;X0zp-#bIIbncNV#vwf<rwVymSf!G1klBE@nK1tQdsU)fV?*+3p>g%Nni)_QM>hKv0IHD+jjFb44}8WVT0|QPKI)"
    "Iql3m;D@W{_tLapV8PP>Qck3IMM^CT47rI*+KiIl=cg7cRzvv|L(S$yBnBPnLGXjOYw!2nDYz;1k>Lr`;U{{Jt(I6_m>6ZC?ec!0"
    "q8JFe@^1U9anUeCW;A|_6rLCO1n7xLx`?~zo|bW)r`E&*<1p@+>l&*FEXmPVm?t_@i@w(-EJg(}xvr!muOF({uhWO?fameJ@{0(R"
    "MQ@J|c^(yV2Umz5MOJG?-559(y@9t2bf|dstBKCv{Ivw3d+iN>7@5cIMWbH5Vhp5|SuT0@(5}$}JS?zuajmN$)&DjonkTQx%#o!d"
    "MT(8dplpop)=xgtC`jVsM_irf2W~@k1?B2AK$E}xP#qqoFMNZuyd<bV;cu+U)RSLW!6LOFmD7afW*h;`Hl&n-!3L3piT2y@>8Iy3"
    "Wa+CGmOA3H>Ac@PFeF^;WyDZJfN(0?a=M1vuJlsJ2dm3R;3<@|GH(7A56vTMyij(QAgW{OT{50%kZ4VIG>>-*YhHa>WnNppP;{X>"
    "M-$QtT2mDas?Y#2nD>Q!_8NdMub;&EdUc>6oiR4YXd3HOvINaCaOV$>@NN^^{cdN5Dc3bg{$hp!cD$~(uYI5(!$T&`gE9m0lJ;`A"
    "5~dMF34m~oBa8Y3OWnV=&WckW*+>$OLZBejYDslNkWCO)PMy6H7W(f=E$PyQrV<ftYs>AfdSv>-MceL$ZzoFE4ObG54D+KRK|{em"
    "%Pd*!=;wTygTRnk6&!8IPV5Guji`?2Mb1@tw;cm4KPJglTp*vxWJ$H*e}IZ<x1oRVYzUWql-7)z08bLH0}cduVhKKI+Qebqr;#LI"
    "Cz49~w0KC3Df{EGAVd^h)0Fvay_>5CbB33PJ80XwCZD1fiq!#*Pu&7tLQ;pDN}JF@k51|sGa^ckC|0|&k%N~@U15sOn@e1w%6k4&"
    "Z<LoER;_?C)E_-;5E+L54YeJVT?p@2zK~)+AGF+SdQg}JBlt60XLJAcp&0R(&6>9OZDQfkkT<K8tJ6|0udc&@E#Cn9-C%D@gBffd"
    "-&s!UEE-k`N1J4`NvO1B@Fd~%)VJmH=D6*Shlm#O>}ofu;>3!m)!Ok-D1R0MZS{+xr6Z@)=2j#|51#R_n@jOM_J-qcDYWEr(Twt2"
    "!q`JSR9|+Q_2naY<t|(d<`ggM2XK0CcUs)yeR`KP`agIS`?`FN+-seV0j63Z5YmRaDa(cr%d@(>g){9V(nAjI00&3>^O*Trm_key"
    "x`<q9>TM&Xa0eZxr@I8!Ipef)O8xoVzX?7zR~+9>Lq1?Y4@LUlc8wDC)mapfLgF1!6Fj3O?l2eM_8C)h7%0J4Kp+Ngy*^$I`Il9~"
    "?OplEK(yyi;2aE7rjSkjfoLG^K@N0A##EUyoYqg2>xi^F4`R{_K-uqwRX<-NV_4Yo9`I%Im*2DiaEcKx*B#Ylm+&vp^_1EUX#_-O"
    "*B16U%ya7Yk3%zk$6<ZW>Di*wptC%x3p|rXub?rlwP91>lG3E~S&_a%9G+E@hO2oTx)U=o8FeC^vPlJl%nSO^O$Ejib`7(ANUyn|"
    ">xnPd@_>fPEooIbM6%0@G<24+u7p<l$K1uDqtD2wdMuzAj$uY*Vy=|zJFSXm{8Z@Jl+UbR<tW>pFfE&>G)AIv<vUp^m(8AvF*YB_"
    "xUpu*g9MqJ!XLiV*A<?I9h+%&8f)3Qa@4eMnm$blG&pxUyC4&#qfP~MWk~xy>k)+rWOF7}wtSAm*+i0kuG5WSSE-%A+Q`R@Z$Pv%"
    "2$%MtGOIahwDTE3j$*Eqy$BsGQ5@Mh7^+KAn5SspVpzPkH0!pKQu`b7Efwsgk=p~!L<}f^SW;dC`HcTlGOf3Kd{c~Q%+dYogTh7s"
    "0w3m<OlJE-cWWfWR8n))tO@o19?(llk5(qTUA7Xc7bt#(Pb$IdmLd<%Q_yC-;Sv88_Qg%)dgyqCgZNVSg-cU7ynMOEDFU7T4lUxo"
    "65^*$4cvm|NW*3S)J5Cky>cH><Tr4vfxmd6sYn-R7~Lxcq|c^ZL10J)^^vI1bYO!Z#?PAp=umeIf&A7*mld|)Sw!TZ;`n->nXO@V"
    "ENwVu%kFAY4ZhnqA7)(u*NDTb;~!cm0lDCTKND_}y0%;f6~TiR)M)t-rII8O5)%fiODR>ALgnh-j6YyM-0i^ZPV6;DV|5<-RwZ=%"
    "T80`)?B)h~RiN@CIhNM5=^d<A8V(Gt^e1TXNPmJL(j3=}G-I~#qV9`XS&c@uGUZFog|)*R{rQb^>5`t;(tUJ7R!)lJow`>5z#Kwo"
    "^#VmWbP9AdE<-=Hx0wR}8X1TWn7AFFx$u^uEX1lZ2EizXVIFTrCCheL07T`t`MKF)Gt5qL{i-!;A3eQlRela6K5Q9juDo)^@*#Kl"
    "4ARf!Pd{>A&=r&c$d=6Li4~kpf8%Zh&Z${x4Ptc&G5(*&%#P0Z$z>K$gI4warel#94Zu>aGs8`Olj_MOz)Wd-Wux+}GE>FBk$1zG"
    "eJSbJ0_3(JD{emCX#!sMzR9ou66s`c%WftlozuH3{j8;DTuM!Mw+u8b?}Ww}cj;#={Va>=cem;^SP~V-wnakre=fk7rAG|g{7x(Q"
    "hZx%Ss=kFaoFyCX&fk4uF5_<mS+F=%FDcG8=QEvqQVu!pl}?;M3sio23-e;ZO2()nk7$&hMc969Hto7wv1GeIW@EtW#2=JGLJP6)"
    "UQoeKs}T;<_IbL^g8(muaAeA}8h2#<k#<UK<a);%Jfn7-l$POr5mh*^9Z=JPB3x=~>WOuN$DymGc21tb69JgvIb|o3rqdCTmA5qC"
    "${{eNqor^j(A!GoC?`o(T0btw)CBuH&{B1XaMD0COBd3_=~L52Q8RTP>~RB?M`+4Fhi2gqHQw+^oZ`B~$qpl{bkl5mK*J7Y5e_cD"
    "MiA^bGQs8{n}!u?T~k_M+;6;}-=k0uF7SnYYn*N=UaY@sc*G;v#$^fGO((T$pZtIw26}XHvRY?6``vDNq0J!_O#s9yvA*@=^^5MK"
    "#icoGUMbsKgQYQ{NPkl33d)KbP~nKRwhzGGyTk<CwYu{sgBOJl`nwC)zJ~fuy+Pl=L}x}6+nD(u1N?OI)R}2x_znIXf^VTIC*J3R"
    "2X-ibq}$D5D+9InHGt@!ivk=+f=ind%bV2c(%;kG$5AYEWyxcTDk<<zZUr5Tb-(?RmK%qtyYw1tYWl7u$fwbyQ<C{)S?9;_P=yE8"
    "{65P77xq-73L8;@)y)GZBMS{6n#K~drBk^Gc*wrFYMU@ex<CcUomu}~<8~z@u(B*3k>>Ly{JpylCPwwNE$1gV9<Mo?`uB1I@Y9q2"
    "kYQQbQ`e8{8jRrX_x?c5U|7G^Y}po2zbzDqiv+7&cfP7UE#2rLB(#wg(NhGT3Vmp?YV@@r%Hl&`4fL}yaE3QOK?Qo`d4gw3pclKY"
    "W~y{2q}5wPvS6-fl*d6^E&1%>g4heN^w7{Zeh-MveAW$2tceJ(k8_e%G#^v)%M;hw8*e=83rt<L>#Pr5t3eC@Ol4{tN~+dccG}_2"
    "aMT--km6l2U3(-0-tLO0$j}N#(#vd)5Z?hD|BiEMX#p4+0&IA2yDcPhRJdpsS26ywCjFRB3$vDKf=?@c1RE%6<WZ{*?DA##JZw<*"
    "k8PMA-x)`uh47@`1+h1YIi;THjJZ(5uOJi*2b_jkZt=N2emcqbY<Rm%6dPfKRd|FPvNfvglf-5)1_hjT0hT=f=A4(n(aQD4xwwKV"
    "&dwn2K4{k5^WO|x3kYgBi9XT1YCG)sU~*m+3jC&G`_vtBU+O%OY<ijcYHD)HSA`6Nq)|;@Y4M(6Z=#^E+3Inh@Wxz=D1k-5!Wawe"
    "TGWR~(3IE@F7#jgWlt0N(X^xHO$JF9`n%MQgw5j)U9KZQsovum<11qEBHti!#k|9jWr+(aJH<VJi#t%Om~UQ$kusH_hPs06!RC6+"
    "Pa0IPFZ(AT{UM1~{iqRJR~{7{;MHzOry$!f&Bf4?PYR1*c?Ju1nl7A|7EJZv2N^MA0A$#U)A@XK2JQC#tonPr*Tyo!>wZ4+wcP8{"
    "(lU){al1qYYcyP92EDok+;e<OclN}I)0laDqk<d+yQq$ojkn-@b1R%=j~#W4t3kz%CGI)X@hV}f7Qf4`xYu<Txz}A|MxT|9N;Hko"
    "@<Ei}qMHC1;P>v~*q5LWdVI7J^hO>$M@aPq1BS90qFgP1bxnQpO8eEn*2c0|glv>mGJB|I0ptWQ6rExH%7ea}!@ICzu3_3<+76V!"
    "{0$j_WOPRkvAM_061K#)U|DBH+Fk*L*N{lTu7fV7f}zV^>#wVXTu3vm&jw=~t+6IN%F2KH)AF)6=Q@Fj)s;-tM4(m%!CZ(ly3iwW"
    "`4H`zWpCr%2lt`Oq1Fb>%Ogz12&OaW6$W37H&D`^9(uv!zYYI-=zN3HA6Le2wq+Ew@al{ggvrYTrA$o}yzcJYHTaNwxi^@^s{Rh3"
    "QT+ocf7b3U?)?`?HY7&{jW<d{N!fxbp;$bY<tKp6C;FFUJ)ZzN;}c<48DdcxN#wh79eg#obqb5j<7z2??yaLJeR6m{_J;3RrcFy?"
    "Z49#^iY7q1sA(qQy#{|F>eV0e4G<vMo&K!r30uZqh-WnVaR_|w1FfuP?!%?%12nR>z3Exfc}GLx%2i)KGdV^;(85$xx;~Z#=S80m"
    "Iy0<zdvX+|FsGP(qwdwD%#gx~e02dOG`KP%dR6SH#UcCswg%-lt0C$m4Lxu6QyR(UsJppUoFC$BKEU6TYQ-)pXb?k~BGB)rP8t@{"
    "E7Nj`H6rnyG=%o1<~=khcs==~Ul3}}^+`4t?z}$?b#F{N=h#z&OzKS(M?dpG%3bOdqD%`;iotzBWv0REfqj9ME^^s_2FI{FeBV7!"
    "08l#!Y8vx0i!OL&o<i?=&o6Nu7?W*PBT+5RYPC?ULatqHp78nAMfh!3DUa--u;dPJHjceelqvxyyZ{o}1W8@2j4A7tEq{np$S4$b"
    "Jk}a?zSZSeAHRQz6qBu+Do!)7IOo<T)ZYhIv7R#Jj5I4qZWymXruPxK_R)*2P?O&k<+F&)uj<prTO3upNsCFPQe!hux6z3%u7iIz"
    "jM`J4dP{!_zorf&y7#7wiV?0sNe7U5T5ks{KCEMCt5)r-gJfzKdGN$c|L^r!oCLqlxy>fzH<u?U(tu7Odu~ge2y=y#1lk_;NE<y7"
    "MlF$sX?`QQY@=DD`??5L3I+J{*bb1wRR=5MWDr7pMh1`pSEOj(eP(fJV0vKRZ+02UuB(bAUYz~fC6;l#Lv0C8tE2|Qh?-jV%V!Ai"
    "efC}wP80t{#N8!x0S!KMhlXq=Q?_J1ET2P+u$9Bj11HXjVbS5%_SYhu#USu}R+!ej5hJ?MSA%9jC=#0XZj<X^aAy4Qpb>ln7%iHw"
    "AAN5fU4zGvGMeZQmXTJP>=v9q15<G(97SaW`KjryeLJ)*brTw_#xjsrb*{Jd>mwN4yOj&38GX050Cmd{=X<@U=0}!S(HEiXmB`NF"
    "iqSf0rZ{V=E3=ACmgg=Ya1Ww7j#wG<+VlEtt1`v~9b@h`z021n-$lVrMASR2p!jEnef`{zH;i)ZA^>2h9mCx!q33ULQOC;$k^|LJ"
    "^LV^qE!Tn-uva;u*-esRdxU7^8AGb8LbEkU=OT>0pd;Ov7=u`|XE&dD8xX24NlmJQ9cB$2q;IB7Ng!x5M^3L#p1)I}jL%L!>)(Zl"
    "O6A`0RwBw<W@UyO$`H*R=-ih9P^dAx!8+YZ6qvkj9WVB{&Y4#g$`jlMc=K5|&WG9ZaB~I+O&*d&es<aTIOO%*-{$0>l~EyoWeL7?"
    "ay&eK*J$#$>7_{-3<wwnd&SQ6ti<?)$Juyp4^)O%>CmQs>YM6kqJW_Fiwi;?q&O}6YDwMQwohBR79eOx^Ulax@~s*kN!Oa#z9I)="
    "A(WWu{-#{~U>e;|<GS48JJ+^*TlLH2P%DB@$ZYlRP+UEynN4QHdymjS#l@IY7XLfnWWpLXr`AmRg)bt=odR%}8Je5p5YZksxv-KD"
    "_`v+E;vFA~D(2W-9%ed8OiLb3@G!RxYS9=%!D4b&Gq#t$;@-Zyxadqso_O&)mXo(;x5rgr6EersxCc0A6Mwi-XX&}QgFT%A>Q!OX"
    "LF4hd{N8o#qQ7izS?wxf8P6j#o4m(^52B%H(%9aD=`&Ign<pb~L162<S)K=3cf$Ue!0HkL2KM_SmZ0f>Gze{4$d?M1A^AlYD>j!`"
    "%}#vlU&<H&$MiBL5bjt{0GuHlR$A7|FR7QcZ}4eFAK&`RITEDU;ol(lTb)1U2r{6-7L4J$mKuB~=Yv(<DOuo1+|UP!=R&hAwx`}}"
    "5t5RLSI0Z3b^adVAXzzI*kay3s_|F0J*bKUcCrCMNHH3c{*4MQSLVF9<W<J;hpx6I()QuS<g1u2h6H@ivumOVrH<o9epxiU$8twA"
    "cftz_=*8|{Nom8K^jKg(t&Jx;6RJR&C=*V12QuILgbp7(Il2pbN#=Ot;^iJv!gU9Oc&?i4!(tDriwci4Dd_R9eiY+x^NHuj_t)XZ"
    "F9xkrSoR)lO*FN*5tDJ)vaD+g7|8o-;1|77?`KmIOjcqATJD=Fd!_2=2Dasvi@);AqI@G7^pyH>HLkq+6>Vj!8<&X7-hSK-!)`<7"
    "&4x_nend)VUdUmp(S-SdX*PV^uU=h7o}td8#gK|TWsSuj#P$$TI1yvIb*I5raoXT(xW;7}xoX<pPW<E~+8}NezJumnQGSrH>fI;a"
    "{{^NF4x?W1^WI&QjI~KgjH%O*+><Y8-v<Qr;4PltHs4Qq+dV#8X5iZ=P8PGVWv|7KBC?qF)&-hy_`;NLx)F7IvWUi9+ac{YL*A@X"
    "0OK+Tc};H)x<#CVH9<W!Q>E#9&ufV8IGQI%9`4@RUQ_*|*<iruxUwHR;qEwrJ-5uZdWk^JZw2MkATKA$tc<a+!!R1w225iVj;TD)"
    "1dflt%fzzwE$^LrRB%R!!D$wJB-7|=O*^ExGEj+dcq%35^)DRjk#GM+xMu0lIw$BZt4t&pnZln*Vsm}gej^-{mCi#KKu}4T5~frb"
    "Pj5hp^BB)Q%`KX*yY}j;YEZPIvHxhU;S*wi-|uN|3!3K$kQx!9oH=SeY<+yi{tYMN4uD6uCiF<%J8DvS?K_w`c;zK#UcqdahM;b#"
    "%8umoCygKrA@#pnSw~+{ExpYJQRw7S*3Vrh1T|b5!A+@=du_>DaMqOL+HipFYZy1sI5E5v$Wp4yP0J&$qO3TR07jd(SFf|o5V8qe"
    "HRx1GYn?)Zn416|#Q)kNgys)2Jc$TO-|+n!fkv`W0W6wsE8LtetgB+8r+OD0mF9(DV+!pEtk$kAOlI@(_K$2aaU3UX=fu?7!SA0C"
    "eymvIy{=_!iBM3!jtS}3ENhPFuJqpS(2UZra9$TR5`v|vP@x)ZY?xBSzL?gN4HG8*CO>=kg|vuaAZXnwceQkZVY+${Svg`LpY7<>"
    "<w)a%ouT@udE|Yw{_m-u%Z=S`m>=L1NiSV_G_@;$k<o-cpk2!6tC-*MT|G#X97+T#!Ob!(<UIEdXfo7KIHYRKk2LW7Tbii8)>$CX"
    "c|}2NRr*iib59pfS1{SJdCTkvm-()Dlf)yX_du6%n3xGl`Ip`&K8j~aQ|NMILZej?DleS;{#t5=M`T2@w1*zaN_q2%QqJ!GSeil&"
    "KKs&J!53!DGf!f}reo(%wQ?uP5vK`@6*Fcw<kA<$zWlV*dNqYTn1|4EMKk=jACjJ!dvqj)=uJ9X@ex6=_A&c&a&(TSH9(+Q<&l*p"
    "a|VDVjk!#~4`Q**H|^ej0bN`Unhb8EoUu8XmjzGami|*U_I62t91CB$Q3}>Bt^6FC*uek4pHqe$E{bgN02VNf9cr@`&pi}@bLmaW"
    "K7A*uAxdDUhx;znZ{<W@Sy^r%K4}?WRLy%zG^WBV*_?NKMhG>4>AdXqUjFclH!;|geK=53LVmO8K4fA<+QpMl>A9-arBK9@UZqBG"
    "_H4Au!w4>mMv!w%Saz+Su)4~Nxd16|@WOcz-n5!X6w{LP05@s{zRJ5T7VrYgWt$YBMumqGiaXwpQS(=wYHvE55f#Sh4cz-+QW{^v"
    "_m#sNB3v8#o-OSdWoi?~h9<*|P9lF;cozN*UdW@G4pDO@zQ>kUuMsiBAJkTqjQBo5{N@Z*I?e>}x(`iZUy#$~0o<QitpZv=;}eYz"
    "cOQ#`dueKp{|b*An-iO=pf`tTLPNY>skw^*Y@&gLG31*ua;!CayFMg4>wd`1--z{`8KdVe+ViBzo(v4Kj7GxE`3qnyW&WO!4E+Qs"
    "JjJ#fp}eVqmzh~}D%&S%G$v%*I2t<<%=eO^f-WRehC|eZT@KacAymRx(UmM}gMQ}+9Q~w<`lpWNZLWU;0FSPzNLp??q<@wC5R#H&"
    ";)(Paj*1eG<@yX)lZ*SU7|sfNm*p)hH5$cP(xI)k*^gIwY_~E1gRVNHKLKd$DDNx%ru!mpm>K+^WTXKrx%&QFh~f)G9nx0u)S@r!"
    "W}J97CLAtuY15wp&s=RFzg#X|F97xVt#+;9pk@g|qa3rS9yM>*;KL8xjxi_WPt_@K_!c7Cnk@E<F!AU*)35fr4tR0y9;fMMrR7v!"
    "@m=;|7J~75dnF6?p`BBa6Y{QNSxcKGrbt+cglc7*9+r-BQMi9b63NsSSrZ&*x@5_3!Eh!k?RVjc?Ijj1O%P~OP1xkIU6MXdUa$3T"
    "xs8W>=A^M7>LS|EvOZ(k><|7)BKnen*Dy1u8*NhRWg*Wn`UC;>jW{|4w+~>HB>H{&>)+8A;Y*FcZp9e0M06<=a#G!-=10lWALk=%"
    "&-GiQw+TLFrDlaq7*MQ?2+8Oh-clmAq$)G~%KjDq<Z|G`F)i5({0ds`!-fvH!Hffz_^t8tTmQivpJ1Q*fV2c4Lf`4&M?Gj|h_q4c"
    "@;-6vvh+Gp*2w|9olybB61=Q{$Qbc@5KE=00ugBu>D$k+zxbvCHYWas5Wn#z+X<K{^3mg#nOK_&`17FRx#YCtlBSoDp~L&}e;gaZ"
    "R}ZbEnBiplYy+y?R@v@|P4*@>KY$fK((>_DCy0F-BypO<2x}3+_=XifnZh2aMy|l$#T4v5wywU|Pr?c*w>WOKrrR8#G>fN$E)NBB"
    "EJQt$pME=QISOJye(!`?ELqfMG?D{cqx4EmF=)1sa7S8v1-Jy&3}<Xnf%_mWW0z$jvEu?*B_=!XvK$;bzPugm?>d57f!24q_>>+7"
    "?A?@$(uDHKlYt8`1#K`q@N1gp-Yd7hZZ6VJvk$7SHt96=dbh_0GfcZ{K1J^x|8s_-hSK^41uKw@whMV`$;@!eQ)@jUnNyo+CvpCe"
    "lK&s}^ns2X$&l>8e-WfxnE0V_1ogxh=*NIKekNi?IDN=3?u|9e%MU>Hrh5fZOg6Vo!$noNTXyd9sE9kb{3_~kF8nDpG50!lFxFnL"
    "TCmo7yGh4X(aZ(BR0H|YS!%Og45IqY@7g+vUHFS(QqtvBnb%^n<hA-gThn|>xFceEC+lyLe+~ex9Aup@t_Pu}Q8<&fE9g^5^5nyP"
    "7J!BXT|AuaHjYV%-hFypLR810httjp=mUu%2W+K-z@X6<vuJr44IE2AIEJkufwpJp(Z<)6I1$j{SAI*;<u#u774l@^q9w}2C05!$"
    ">{7)MH0;!Qg__k&HteZEj)xQ;k4hQaeo7wazM-wHNU`dso;Sddvbz`YXI84Jptmh7Z&e0<1nhUw2rAeUHms*U;Me(IbbuF6sR0o<"
    "9LIL!AkDeG@}G&Fu;Ka8`y`Bc5uUYY9^1l~Tr^#&uHy{z?9-&@GYoKi@vDffB$lJIAU@l*B*ZxGleR(s@_^7Lf5RToaJ|WyBKC7u"
    "es_&8i}xAE(q+$re))P|FGo|6u{`T>g{`#XsB&-4Q}&~s#f7p7EiC;!pB-qatP|^W%eIMa2&z!|0C#HyiSL5cfAbEfW3hX5e4X=F"
    "e@D1{LRwj{voQ#hbp=XRghFKWhuVG#*adS)ntu3bP@`~cG5mL^XR8uEYjI9cVdi%C%`2QI9YtGUhmgtcHoPQFZw84+FBA9zqKhoX"
    "fP!J--eO2dV=HY&7=w*WPqNDTzasi<{e%FB!@v(3=@<MTs=@0{Q(EZCan_*=R&<3~Z+6g`D4Gz6W!7rHWfJp!7Lw)&ArG9W00~N2"
    "z5jPMQ;#5vh3tV$L3Ol{TY>&xWE8o~Ah%7|cHn@VT&H{{e?`fK-1bl|7TgJk?TnSw7IGCWnDvKEh3a&{{5f}1vtf7IM)7GP_33k-"
    "uk)O&_AJ?&NUM6GPv0k1pY018Q*g)c6RNjwQqfa1+q#qnQ+{jRbohx+|1|jtR4LFmEijca(u>|C41dt?8p-mq*F;A9(!5YzfmHjL"
    "AkPFt@i#~_C7tOZZ_Ah*mOtSSq)Bpms={;(1}aeoYy!{M2jQYdC!fPwU4E_4GzDIAGCY9587XtA`=%2iw6{@XV;+~UVM_oMku<#w"
    "LEkDJQGzhu__cv!YN95b0RAh;NL7eKe*Aa1(is>0h3{?~5T7Z%E$U%+aIW^42|}%6r2Ofi0W*#@k*Y!3tziG?MNoMQs__kaTxf8("
    "Vj_#RZ}ergt%-XrsfY`}#N(}8z2R`LC;2D@^asc7Em$J*_z-vt*bL9ouV-3=fE-ipv_e|<bBgkg=?0->HQW026EL1|g5<vqb$r-l"
    "bHvxiE{h)91Wwg~RZmIKy9kx=IM0mAj%|Pq>9@6iA{Tp}eUPj$)P_hPyX=alB)UyhBjP-n34^^2^a?!FdW^Z(6)$KR{A?{Z2=G{_"
    "Nzyc7$MV|Dl(S*%;w<bmBR=kW+AtBSVsHr{GnrgTzGMA2I6dwMEZFRgAHch!FgZ>b`s6S{5oi{0&=n~xxBx6C_-Kw&QyHE^kcw2v"
    "uGs<C9;!2Z|7m5Ev0`99JB+umE7Th|4u7bTS{W-u(+#<C-)l63;etUZ(e!5`YeNW^p4-_r3Ko?&{u$bmM#^`Gr_I)EA3pv7PMoY_"
    "lz{_RTDwfjP}4x~-7@8VqDtLf4^2;4ETHy#@!~Iez6y*HI<AR{$^fYMr+B`>3pj$W3UsZYE9LxD7?aj_iyaB$z<xSCZ;7t~4n%ke"
    "J&K}XVMV8g7w$0hHJ`w&82qKnD_5^O-MJwZyboO6tR}V%tFlOkdz|Ku*Q0wz4&5Y8lk9R{WwHtGr**hKs0(-9R3eS!`A>(^!R67`"
    "JoG_@yhA<|?&P1$HqEUveAK3Sq)zyU8lBx$Q^-XdMyQhM-{nX=cU9skR<*nt*@O)1hzePDHuQahZ%6BMU7t`<7yEaO&0Xjno1J-k"
    "lF2Jh36F_^b(~@6HzT9kJHxuo5?ku@-E}k50DUcksZ|e>_UUhjwnV5OWV8sdFeoc$fbiYxrS(J@f2N8uq(qiF!wGvw+n1v;a1wqs"
    "IM8)G=NbsFFt!M1OM6$%H!~%Ord!WMgpt_lH$HR8+F?z*I7Zto&m2mEcl9<kcrU05czx=hUQXk<8o4My^5HXNOhOi<B}<+@y;0O{"
    "I~%r#YQCD)$P#|t*{zovP9XJ+x9A-?AWfxRii4<B&U_Y{DuvUX1l#Puq_8JQB7t}St?;|NL&)b7iX9J^W16zrr9qgQ_4Q3W3>ZJ6"
    "1`9m?Fi;FZ8Fz(OL3|R#*EDZbx?r6}YL<1?58;MrSyHppe|isJZXCwGT`Lf|1<YUtp4t{5<P*Deh_7y#W2YxHAM^J$OTf2lF&H`|"
    "!OHyQV(+Ms2I-$n4VyQiUVSgji3&+$_hh}(eSv{Sz@OIaL&Aq>3Q$0zfVde(GIW_Opa)<fX@tRxjl~%a#xY!BQMP%&)rqTfl>3fO"
    "G{$ky949W3C7J5Bx!%inVnD2<M%KzzrC;l!#1{5Fu3CJ7AzLZb%UFu*4cRn^)AEhq!(e0n_Wr@?#z@t*rV9f~6yz__6hd(o+2<05"
    "<)(X~a{Mx3{)l#U)~oeHPt}NmpWGf@rf^1Wf~gBPS2AgD?Sm3v1lKY$f_c0d@p~NG(W#ee_v>e@AESh|mWXu=AcsV7^V#}4(2Zcm"
    "H3Bn>vR5<Os3~MTZW|KV41~hxa3m3CUohLIAO5D-CSrK8YxV8-^JVmeo3)C);aDNDT9=p4bsNhk@WKOA6b3>?d|&DT^mP=bjv-Al"
    "?MVLwe%YY0jOVYPjl+QU4dA(S(vGrvX<pVu{6CXxbhO&irB13?e~*|c_oKRL$V=~L07EdCQg8b?m+{u%a)LV}p~`9MchKXqV2#Cy"
    "_Tul(7PWgMOf{rKdm4CiZ4c!5D4DDIka-O~jxN!#g@T1S%0&Hhl#!o)Imj~^S=t7TKG!ZLm)l8zoJ#WgjTaUQr4?<GzpZ+%NHZpV"
    "WX>c;5)kP~!*cakg^^kX(uluJtB?8qU4zS%u6=k&lq{jkonukmcT-R!o@p`VSPOQhGlRa)2N9FdW1GG|h?r{_r1PuK7Af=U`qn~7"
    "C$WM!v&QF4Sll?p*YaXfa_H5drU~Ct<T)ptTz#_HPDckv@T0%*0L<v0Z8O|_3xxXHHNu%vLRbc?39JG<-T=?AZA?kgcGH@N%C^Li"
    "KE7W_JRUt&2L1Nk1?O808RX=nw^G=IvVzXk*bp+KD!QPG=_)nWi>Ur%brTsr!`}L6HI6uTCA>DPRejt`C({MssdZ4dsye}!cK$~F"
    "-?V>a9FAU8!wF>LbZ0npZC?^=*G9>2wxN<D_274BR+T{_2r6;v<YC+98+~9fLq8y#3xh7bvRy0(ln+K@9>marU{gd`GZP|HfSpBH"
    "AxQY_+p-T~{b*S60$w{Fg}kQNjoLiNvB>AKjQZA`-*KC)-@Im!s{Dpp88-`qp^YKlTisMb5et&ja<7*&;TtJuK)FKYky$`-jEAG4"
    "Q2&|C&W*$P3AQVC&BE)UPLIa{enI|SC&5wc0IiFg$m>a4xzJ7Xc_4fP*U*E0rZlU*8w4KWloG1Q7@;lNam`Aa0`OIRwb?sLZt|RV"
    "H^QwxZz1#0@Qa>eTdMY%<B~C=!jhOqZ0>d7w-%?4Q*7&8#|z_7RRpgE_EYkP!&dqS13iUR&yRSFkq`?Jp-5iV*WwU=o(X82M72U+"
    "%t`WQPA6SVC(TKxj$PLxKh;zSh0<Z>3k!@)%s{-8F%TU`zEv*do`+RVLot5Wd0?)KA7&MoLB(Kk?i49gz6&DA{8>0X2hUrjAM)c#"
    "X`=t{2w*DH$(u%Zb0sJQ+d*RHA!c8MKh25^Sm2bb1Rdl<y6tt7l%U+#fe7~RA1!y#Fw%P0%K&5ZlY{j4>Asc2{Ds5icG@_l-^joc"
    "JMU+bE<6wlI}WbPscuIOSy4xHqz#oKo=6J6Nq4<BLSb72#cL)tP_r{%We)b%nE_=%3s+*j_72J=U*5weq}cbL?%lKXA3D2anqwW1"
    "iD8bi*25sPVeFhfMM?A~H`_Mhi=d$(HVdlW46EMmA!!D({>?OK8RQ0-1Wg3pRas8ve2PSn{d@3%6cOMY{(v3sJRB|NOTE*y&K2ub"
    "*ayf*76g>*grH<^n)t@-vDwJ~i(v!qSA`)B(!lQ;@wk5-cQv`hAvV9gl2@IW+w+e}Ujf59duAAeC*!)MoDkfm2>8(=;=YpI1HYl("
    "26~{Y5xHWhN6SJqkPn^1(=hui47u!O+aPMjzGv1l3FY%Sa_$M;Bn~t*V~m<o@Qb+3eliM3KuM5`t03cP(P2|jI*r-tWT=Ssp4X%H"
    "FrN1f#&d8o`hFzZPXG2KG~U5b(-+N`s0E0|z}IPJzg~JgpsHuicsn@LreG;x;mIByL_*eX3Gc{##H$6*1d+;JUszNSq}hJzFEenG"
    "^3I=;6$Lx%CYIvJ4+1I9r9QBQaYvjZWqtBgl8wXkE#x_2LRtMVU^U3f0};LU!AE=-QSyi~Dd9kS&X=<_Jc4l629$8B);QpF#g>&`"
    "50OJFZGDo^z{dvE%(AMGNH_$=s)Mu(rWTfKbcu*wPig>t7wMRia4^Gy6*nn?Oh^Qfw>(>2uNVWavxT(~fOlVRjqdl$P2UJ0I%#^C"
    "mpj=};(%bZ+jG9%3TpX#DDxVM?4sTZf*REgu|<gG&}!<O_2fEq!7E&EQ<b2UM<i*GO`y^6Gql#or((2;&(%GS2l+rPtx!p>f3@dZ"
    "CM%tEk7~yoXTE}(80XC%bX>)Zd)C3srg&72{8yr`gwXULTcXos`7c~2gIEs7A(-0&=J9p!W0nIdFsx?wO#u=>(iN!xC8g{p$-Tg?"
    "(Z<R}$;XlSy5nX<LdqVhE;M0e`Pf@Cxne|!R8}98eW$e>>RqlG2^}&gVuk)|!&p!iN^nMk{lN%LfPH>fEmTA+=YB=|yPOAkG&TKI"
    "21n`Gl%T5bF!%#g9bl<EpbI()|7-!j0caZ*o9GYubj@oAqrMUT3G5@SeMPw3ElIxxfz=6%O6l$z^4etZV0zHPA?j>oYFtMfkYRYc"
    "o%;@dp7uGha51`)KQ>Y6GV-NWDCS32cJ7sRs*mbq>(oV{()FdR+oD`wri&jSVtYVRb`AMT%4LGTlE8r(TzRyN;PwbSmFh(865f;n"
    "!VXh166sd3Pa~rJ<;yujrtjS-tp5o$gg6nvlPK;ISQ^}az$}qjVdmQL+WlLq?Ay)JDA!tyY?!F3?5#Kp++T8Ip81?@m6k_Rx+5g="
    "Ao`T>-O_#go>1o1DPNkW;wB4^`kH0wk%+5D;0bQ%j`i^b?LbNs%YXd}WByf8yiM?Z+%c9d3sLx^W*jp9V9q3pe#zF^qNf6rUd4-M"
    "th?Y&HvoHHt!<lc`K8qIsML}kzyk@HjzW%%XzHMq<0}DK-y89iQ;q;R8|T^U(m2>dsAaeV4NCl7oki)j?sPkc$s<de8y*;?R_PJ!"
    "y)(xO{W-xDEVwmifE;jG_PQp2|83fRDOM~)KBCcxEZplrDWL3&M~Y{E1k~ECJ74b_ThlT;wRzfrhSX-l6J<&jYrE<+)mkn2^UEs@"
    ")9IK}ZD$QKDo8GT5oeR6thtG>2HmRdHuDcp^l1#>G-O~vs_{Y}YJ?8Y)f!OA$2iU(f!NTWal7R9ty99h13~+GHpQXLQ`C$RB(=vr"
    "cAD^4*ie6-3@pHal_|w(V8Si_IJc~{zj9Wr{dUMj7NzScW{{iBwg*DBb{S04!vh!QBMxD6rYXCM?%oj~;Bt4odm)^m0pyc@$B<Fs"
    "HC4;Ry11Wj;7**y+LS(!!%vUf34kT2YyjshI6U3tw{EV^-WQuGnW^)!hXKOM_WJGVeJ|O?HN;h#)z>ntS}&K}c2Z*|CTy^ozmpAR"
    "CJhvV%VTb*j^HqCB|Y+5HbShDmvuo`0%e<gW?MUsz_Hcm2Top2LHWts{Ke^9^YoIeo2Z>MZinHi8%?(F#l8m6L4hi{1_#mS;Cn4G"
    "m59vqv)9ycEL5ouO37vSU|^vbcmB2M9bP<D?URT!uvlI`7PnxL1I_DDPy{{j0R^C&>8+!lwE+mMQ<ZbR#Q0upWR|wt!9;$p(uphi"
    "!@5S%JG*6<nUz8Z#-3=liXAjavuY4ii6&4fd1CJ&8$}uIBF~-_;l7OfT>M{9Q3Ao}J17N;&SN;XiZQ=^q4$nm>^2#RS$x;`=bq*_"
    "8E?68|3uOvRZ)`qJJ4<vk&2v5j+<UGcpk~gUb2&p&frLHEP||)RW^Vf3I$$B90HeNeFDBEx@;Vi-jB8wz@xuxp!&b2MByLX!q~ej"
    "erJAg%<MWFc+6e}u$j&yD7n2yrO4|R{g|2<hg?w4BHRWi^XOFxNK2$4GVPCo&y;Z9(pfxc`>&h%RSrX?*U!c+Z_oc@xfpkUavx4i"
    "*KDMw;l`F1nlFG&OZj)YQ7zP+BVgu_G{L0xl-kq<W$4%x=&~$ZA(ss1=>GDd%+?<e@OAYbXx5xj;)&v@ogO1Njd5sod%v0WdqN`I"
    "ji^O|wa{S}@~IfKuXlTl$#MsGUw3y#sD?oTcxIr}h}ACnP0=>A)PI_H&pr}_ftWni?Xc&(_{3zg7<=z97fK<M3*g=;l9Y(dtJ^J3"
    "pS^x2!fjWpHsXHL<1>r2Q%y9eYi5x3j9O-X1wFbli<^CtXm_$H`oa4cQpkD-_tj<*KD^9&QfZVEmHZq+8TeRhw;5}Vy09+!%K&Fd"
    "e8%HdN*M;}=M5-ltY<zQKKiiIQ>}Z~9%?i4$d3&gi+lNhf#SKZB%p3uIwD!E)HX*Uj}!T*8l7Wry}XVSmcW?Tyv4?R29dC$ooZ`M"
    "TCWA1JBgUn%v#KOe%n*k&CX{&a1;1)8w|c~e+<Q-P``okp}Fd5Hm~kYSX#JsK4rsMW%!DAh{r?1(@8@jv`_+yxsbNquql*$o?w!F"
    "3(y`K)iT3^r>Ai&;Z5fpJ8}Hp+S@`KKTgu$2*-5d1nB=i9^=5LG=VET2G{?PXueKLRrV%r5Pc%%gg?^zmkcjl{6_esvUX5Lum`^_"
    "v!=7-G}?c;WX_<!@n8sm9Hg#<QqwS<s{z-GZ7yhSj130IsbPxm#{u+r4q#E#DQ7C4;AR)r=*K!`vWx$yqKiGeF$=V8RPS6iWeM%p"
    "N;Y*7sA!y?BIyFffP{4~Wm0=SUYAP)C#tu)AP{zH@^^Kp@`@l<55JlvRZ9Hz3_q3{t)bm@%0HkcawX`lU4_dT0OT^geAZVkoHnBE"
    "Re?aH4Q5B~UKoy`tp9jmK|#59WOrA4y$yE6doI({0-Jzyg!teLsV(Oqz4YCAjSXt&9Wc{iL*7w=?vRj!UxxVz$ghG)zRC35u{*ad"
    "-^Q4+{I&tiel-MfY8ysqTAmu-wNAtz<<0`_(#`ErU+xH7>Ib&Rf4L5?X$!!X&XAz5?Ka#6GB!suh+kFHpqr@8RS)5)RDp&Xo=|}u"
    "2xBe?NysQCH=UrFrYdQAC4syrX0{xsw|c1Aw8kApu@$sF7eS>}M@HareDrxlqdu)3s!|_sW;WU&sPQ~kPl0uxqEQFZ=H=lUyC8N+"
    "as@$I8=Eb8!{3hksS}!wXwFt~O=CGO&@07}jw)ap!g`k$cen*j!(Ym^70!wtbRp*xmXrv3;S!vx7>F~E3_(imyTvh{rz<t2D~q{`"
    "lM%qZ?Z3bpmWBMO(PArG`tU0sx3)s+FUoGm)JM~R6*msb-ttpi7d6=M61jB`g<w|}Nhw$ntp#8YDp2JvQzs7w?qUqbmWs(HcEWtc"
    "BGV1~t`K9Pny9Hj4N|n_E*TfnyC$%59TK@$ZR_aW8c2c=rk94eN^3J$C(Df-`wL4!@ICptf|69?y>>*^2v;#ZyJJjeyvZG|vVod+"
    "emQV3B7Fd&U8Svp4Kdh(heW@QRvc}#r~$fgQY=k<xbjmpo=TCpc?$5^vwerDS9i5HDp4E4Kl0UB3_lg<kP`Yiv2W_W4XN*P&?dcA"
    "n0}@#l<TO)SF8~?QK0ou=B_^{n03<Y7dpK!hQE=r*1&(PA@EPmlCIrKG<%0xuIGB=e2NTjPkA;sC68{T#V{3^#03P@D6L+>cKTN+"
    "0mkO~_OY-^#yk#_n|!k0W-c+^Krvo~nUZQirqI?Q;sMQh0w$qyM$UFIn-j?w69Axr<|qtVO3M~&1F1cq=k7q1V|5DqyxUqg<naD~"
    "!L|--tr!cYzl40_-~q*IEMX*xW~yXYB1zZ+1$XUQ`)y9ZQQX0<MBQ&443f-LY5s;Cm6`=T64?}9Xw%sR!EAr`dOTxy%g#Aj5J0xf"
    "%PU-Vx0fGMn{}Nh%&|*IV+zIu!Oz`_oIz0F<d2~;3t~Po2m9Rnfvx9Dg0E{|IE#MqR9H1c`&1gM#i>~_&R;XTcp2K|*S$`>5_M}z"
    "H#+T}zFTR6fH=w%$gRN2>zHGLY66dz({%hYDxcYi4&@pMfz{u*p+8Xm*67-G?kCkA9sX8qt=D>)nh8ik`Ed*@O9=tDHOzL3`2Jx`"
    "#KlSrcQgbRw%Hp%(jI2zrm5hcP&rYY(X^m$>RM1ko}Vs8*{_BJT<B;PC2USJt1Hpt;UR_ublzM<XtxfoGs>b=7F~qYgz-#2lHfOA"
    "lh`6QoW7!BZtDBrsr>i!ATQ+j;Z5WrE~`uB+Q~=vUu^GL0);13Pd*@K&cA(lJbp+O3M(VAIhy3<;!9ihDe|{^w8dtCF=2ROs5DTl"
    "&}Loexty1l9j`{f`(xVad4#_+;{hY}(Ta$MGf?-$e@yI%RQ5pD!p}MIbY%uSSFgR$proRKqv5c%T?zsJu=by==nk_DhGuXXY;LcT"
    "e@VO0yQpy&W@%I&Ye=5TJsvUH5G+&M5323t>nVXF*YUjQr0zZ8-YNTL_Q{Eq0yW6aeqHgHlM3GW&o1KtfX>f)2S{1VEOU=1R12k-"
    "&JFH?9(V<ryjP+QX8feOi{Nfp|D^H$LLl2XJiS2w&0?%(iM_)-(dSYTg8tB54^LE%ETFZmc7(m$WEzrpgSVMqY`}u$&-RKLlY~A^"
    "bdPy>`+rh}`P<OvJN=N+JWTA7^FdPms#2vn+xz+y?v?jD$r^@+0r==B0TEKDSFDwfWQj&M4^TMyNc}GsklC@$)1kC3<j_otV{Pd0"
    "`k5nn({=`6UnK||8J{0++D>?atkaBhz;rQBqA*IBbtd;ITm|o8iWOUgctq~ODL)sl)T93JXM;d<)fGM@OAM^zH#fkjH&7DKcV6wf"
    "n4IuDwPFOebwVyAX8NXiX{$lS=a5t(-#R>c>dX|V{=u0iU{#SdGk_&9O64$y@PZFNku&sdWAHi=GOX#E{EbOjH@TRtazGK%k|D>*"
    "^%+#WAxdhDpH<VmL{8jV`P>#h^TIPTLBPe}T3Ln|GhF-4@UTlm(B3p-2aQ`0F2csqAz}T7756j7hNp&zu~umvLb6d2*D0BUA{4Wk"
    "zo=gV=Tq*z1GduWB2QilW^yr5d$4VJ!zS|#?~jcr6BK?l&&TJhHF4kGDa9&)zr&Zi2JmUG>YydlGOoxjqTwVgjfrzs3$%nu)F$6$"
    "6LOY4iqVLxp3*l&4%Gy&?sfmhKUfjwo0MGe^5DG@qplUYA=dOUq7ZsIc^=8@B+Rfctz@*nZzgu-$T)Sa=`^|u5zWxlgYC_E`84_T"
    "x!uLy+GiVD0{RbZT6)*ZRl%GyDgM<HO^qRakr~U;JkE^zWr<WI71owK(K%8+@QC0YNr4#6oipxw+C&_?o0^pu>@w?Iu`@|j5c4Q1"
    "lUr0VY?h1|lw;s%!|}4#NvRODt2!he)=abM^*0nwwvixO+44^Avs^3nOcBeiD&v*0C5f#UxgYiykSm^RX5H5J?4Baqp{WQ%=4)Fm"
    "ReMjvVl#i7e8M_vdirH>-Pa*TJ;LnDDiXF#7L`3vCopqJGx|$}A=BptXi=h~WEQT!AM{1P;fa}yq2k%SvSlHZ323J??PKsa(xz-F"
    "mzovkMtE#Sz|UFID=VK|?zEpxxXF~;XgL|q%rh7Pj`w*aqR4kD&WhU}B<R(Sy`+2aE&7%0H@HW>FR<C-D%tOmmu=B9U=Ws^EWjt?"
    "4*vtyWo`%03O@$sf(@)FrvC$Dj5hnu{jxw9#OAkCP2JgH>yYbH`wKrbuWhNU+BezuVDP%*B?T3sKp{|(UlBGyW{k(Pq*h`CO<6Aq"
    "Rf=NzGVV#7vT>xSohV9xw2hk71=1~;$3!gAFQw}>bLWUVz<>H(J9J#+U`43B-MzTZk<ApyUAB%Ro<`#WZEON?Lf}UBAm~>z%*@hV"
    "W6>ne4vkEKFfSOTgrbkCwvv|aySHBX9*}9pRk+t=G8&<Dn7>ipEn){cei(<o<f?2L9u)5ZdLMtZ4_$N5m7n;jO3MyD5+#*!7po0`"
    "hBMCh5k&n1G?Dx+vsRfExV>pB&1k0F14KEGK6;&BbOtRrV;Q5|>jrl!lD}H*flc)h%vw|p8GIrUi?o~$+z4={N7WVmV0`Wu?u@z>"
    "0Rgrt`jSy$r=Jk^P=OVq9T}lcF*8EAx@RO(#f3jhGz-#6*G`qpB5T`eltJKLY>ND-#C8>@>Ff{cktSb?1^~yHJ;P!&dJ>n-ugS$T"
    "4$UAi_eZohdDxF#HWr-4!Q-sRQ(@<^sh4mMDOrp%sB~l8;20Z*ufWXpKPC4;KThlVp@wLa<d3UOPMjL1rdx;IBJ<=@07KRH-eU?`"
    "|FoED6J9fsVWm1Rxhx$n;GSvpBq>P6p6%dQutUF?5zJjVq_NhASd=A(pM7?v(}A>V8E`2b5qnY>)yO2-8*MIKAeA!n)7QDnk%`Ed"
    "d-y477Wr=FMNyrh9Uhn3tmrm05W0NcGo>Jj>9i{9X7xCgTS)t*S78SB4P2RuYjK*DS@NU_m@xR*^@;&s%#?Nl)&z+tFKCN(W&qx!"
    "8jqgF1J?0^-40!{F%d3z(WUjTfsbfq`nEjFNEV@|L6mgi?1zmgU$?QJNClHM>xa-BAmZfQ`UI=t7-}0rn5qy$N~K}#z-p232uY7l"
    "qStUv%8w+xJe8TAKGhu@P@2mEx|&pUz1<kKSh1$?!7mXT1sCj-!O2?=7NF6ElrXb8;Z%O!^<C2LU=*`%%+a?fftu;BxXVb;)PieP"
    "(?s(Ud3$DG^m_A5-h0Gz<v^`QD;)T2-=d;adsqpP$op$FPH|{0)L(r42^t4$60wD)b~-kz!p_SjxMPtF*)@~~pr>j6)(16a*)XK<"
    "kOi$k7n<Y-Ov&L!_br?w9C^f$D<5_#wPgvPJe~|_5H-_H%oq`!z|W~tO<xoe0F9o9ly^^8WZ1lJaU(QHjAJe1GeN<UN}wV#f-B<t"
    "W9EnzzOlfOjZ8(sHKg!Jw^$$#E|Jbbg@Crs!OZ=F1`7pcH>xzf<00*}poRvvbyhM8i@`XwHm(kb&Nw^g&9wOxu0Y%4jPd_b3LM;3"
    "o_29qNKK{s7ICX4dXT!B{Y<z{+kn!fpTAiJGhGLXg-+aK47*u>gBJoOw1_2O<#PJYNYBLFP~|vYV3)Fy8TxK_?GO%(;ObZq9EdlY"
    "Tr|$W&Nn;{0IL+VLTE$^V9A|}WoTl~&w3Z!7Agi7DW$^A3sygWxv_Pbi{8KK!A~ZZ{dU}O+N9mC!*0W&po<_p1RI=44jRti8!)*E"
    "QO&2R;4<I=xQV7F!yQKUWlQqE(3R%POI~t0*k-)PWo3m-J{ab?Ih%3*-+!?eJ|g$L(e4se69p9W1Mad36j#bM{OCBTXMx?F+PQ9h"
    "rmI=o)gp&<-XVQ76l5slm>c?Yd7OcwIm6gP@Ahh^Ib_&DekZT4dD;rrsL~#L%6#8ANZNQ+-6Ce#l#T?qtr5OzZVMW+GeMih(dLg`"
    "@czgtM?GxIyIO`-$qNCc*Z$k~e{b{-a3}|ijcc%~gdohG|E(;ccx5$%#EyQ3t02gW=%lC`V$@w}=S(-#734^h34k<Zv>;7Z!xXYB"
    "jXHxhS|>Y+*1iczOtGkU%W3m#XhdrxPuFOHABzG1D^AwU<i0b;zlCi%-YnXu{;*+qm+b{i;VpyqyytZZy!TPtuF@UlTg;L9O+ZQB"
    "(|tFNRht9k>^R3kYtAP9WKl5Gy<?qpI7Jf-MAx6+);RV%;$!PL;sP{hvrw<k^4Q}9Vq(}K;gcb0Goc|;z*Z;)%lDRyF!k?hf-B5-"
    "d!Xf`J)KX91^w|5U|vT8Pry|yl_(dq%)S@n8f1FH&D?4i7-0_|zgXJ)N9A6L+ZhM!rn>iN`@W|Kg;2%g5)#|(H#n#2rO%<VZLbLI"
    "?&Jp6Mhx4x0Dat_U~)OJg)t5GnV&6cQ)c%oiA2z!yUz1}^H=1BaX>Nsyrt6GV+IM|B3rKTF`D8)Idh^!+!Cfv!j9AoMMkfjd419M"
    "q9D^lH8vgaAy7U%T7EQRFrcWuKP+YLK>Z%Fnw7aOps7m-cg3v9c{IpoSK^}!y9e@Dn`RRG-&nZGE#t9O8pwuZA8>~q2)+vGZ-_ss"
    "qqswht}^uReSK(#Sgq<Y30}*=97Afp!m3Z1luYjD+(~fA@$N@S*zc5G5kMh<P-HK)CcU<I-j5A9G|97cCe-J21o}f*aMrlTC=E43"
    "mFBo8a!07@Bhhs79Q!y|wW7Haf%^qi_nUXE=dJf$1l4hObvQ&6m*HnOvNIqNt+x)@ZMvA!)xh1i-jXj3nadwO&f|{_$g!ZE>u2rp"
    "Stlc;na|i1?VV`%#<;4Jj`%FkDseN!Eiu|^v78v^^u$w^0tp}Tn9d88gc;RWWd#W(Bmj*#l-oUj7Xt7Iuar(-kz~0Vg=S5IvNOoR"
    "2Iq^{ruK=2l`+LFW_A?<L&kp{N~hkF-L^4<X7q26xALIk&Dpxt3#I5?hGc|?GD}(mmm9($xxy>awa1FK$VR340VP=r(Qj{<)z{z9"
    "y*i>cwS&|#Vo$#0Ah5uuM>By;-ZRAeeNhz+>(^JudN1OIu?64v2bIi~h(avl(vvl8W!B*I&q|<SP<Q@~H=Ow^5iSXtZTpfCT3_K*"
    "qe>e<VkQEg0(0q}T+)jw<5h+AUOkDGSD}zjiTo+QwH0X2JMv<YnbU=1I}Jy{2SU#2_yi{emn_oMx(E+xi%&8{A}SV3r+;-DE;^@*"
    "+@?@lSI-T&yzmX|;^i2dudqPMqTHifJI$oY*E#Was{!~9m-VJVC-QEIl?PX+Q6jaoDAX7_+i8w>lm8W=j$k*Wo^WQi1~nT0!C0>("
    "1c<F$42UWRY1G%50%<5DVSl=MYkrC9s`eDV2b~Ui4-X_0W%X?L(6Ps{(;R=2c+lViFT*pN_5YsiE1!pGsjZ^m1_X)3T5eKAr~ap+"
    "g)8~&V;fwV37eh6Rpzeo@FK`gS&UTAV9j&~FJvn?8*1XF;0!{I05{Elx;s8%?PD|$-To}GQ99K99T8!d=2*NUxn#~4tWi9=<Ex}N"
    "(1#x0Qz^fY{XVyIWKOh_tL0-;0yLD66l}Tsuk7u+f^{S5NeXueJXaF6(H}^fw5KK03V^k7r0-=Y*Me#;1GtSK8i`8MOgp}mDGIb7"
    "8f=Fi>*an43oTeB(I=o3aREJpTY8aiF!pP81PGXMcu1#aBg?pgxeR<?$E}S?2yxAY7Yb5ZD3G^y_=YF8V)8_%!y#=rb(!Wm;Gpmt"
    "ehg9kCH5Jtos%kr<HZ%Asc5uJ?|?^HJ4kixQfeuxUIc+1Q`w$91QS40Q*4m7N=0{g^wEJ!SGXk)*6W#hS_a>OYYt==QquEJ=bOFN"
    "^T1D7?IyN+K2pZmY>2eqW@+2SFUGV|<xp#L;wrL6`H`<t`K#3gqeWk>GlV-?n{z3TJEP*!wId_YpTKOOfV043UAYKPDL>I}$;me1"
    "U8ZMH0m(s8{7rsHukyGlQ&IZ|3p?lUXME9`M4JQ*t}qo>)o`!WAtl=Py0t>b6dvWO?Eb%^p2)Y+5Y+&FIi61|dIG<%2*+%d4x2Uy"
    "5bpb#rK)R*!2go;Vw_chE}#1svh%&DhJvxR%gjyr>GB1pJ$$lrRGeHow#`zK%-}cQ1Q>$3<g}@kg=j2FSs3ThDikp`J9z`Abv!I_"
    "jG9tpJ!U(2Jr)gM8VF0~HlNSK+hy3+0aOdRG~Bjy&Sqzc0sB$4>nL7v%&xhO!F3$y<sCEECmT4tk4iM`LX7$WRv>!UuI@3X7A+BQ"
    "3d+X^PswPIu>D7SIA0y1+5U-p(H<3P-XrX3Hy3CNF14Wupv$5cDN3b^i4UC+38ZJOS?UR+p1r6-h*b#w(wNvkvS!aQGd9%BD@f7T"
    "&K3I0v`vWQq6SU={p=V)bbcHFjdqJzN5{)!KA$Y9mO(gz+a;6ud8KY^@6${MqhSa%a$rg=v{^1sH?!%|kEtRqd<g=|&X>mH=@C3L"
    "N6H>(-N4SE*}+BUS$zc=A!n4yn8y|EWWw651--Rd%1hn7`;|J11)ie85sXnB7FjN$L6>g|k0B>n|Gotv<Z0!q6V7tN*fja_AWjXE"
    "HN3iO1vUfr+5Hyms#IH*S9F4EjuaM9#OI(ZGR4^d;Xevjo3*@cCUbQh7%1q<xM+){e0kg39L5$c_sy%|l|QDAX?##O+py#0b`}rs"
    "LYfSn3p0~vkohja6u=E#N6UI#fDjWc3@ukjsnX6-#vmd7jy>(;O64^4g`qwH$wQjPUibY>0c*(!d)2VkWv%PlHQN$ATQAaRHi|3X"
    "hBV}lf4Jky7)247k5Gy<C#n-WCu!2m&CJa9ar;YK_63KmI*`2Zm_);h<?;a#XF4nc%bB-i%ENEx<g}J+!gS&t+~}c+!prm=sRB3H"
    "`@RzLCxbN3RZB}82cM#Rux`guX}adtgN2!T2iGUPQtr)myR}i)=gtA5sG0z8IF@hh<7&6cH_BUM7&ql;7W~x)yA8D89?<(uT=eH}"
    "lyS~a^g#emZ#WQPi^IJfCu55Flrco5ymJ}ole&>21!lR0t8S=dG^Luf`j<Io^mY611S<N=I-?q*!n<&FN@v<Hqzb3S@^Vizgyg&C"
    "azOSG)-vU>X_+v$y04ajrkTl1^bjh1k!j|I@s~*q<MZ!g4dL{Gm<L43#N(518K>l4V)O5#V&S3Sx6L4JXeS5_0@SNY0K|3HmT=UL"
    "ShsJFK{gZpo)_1Cj*3n$RYRkJweX7gWTaP4{b$@XWt3zys|XAp)1CnfLac-5p<9C@hf}H2Z6c;Dc<<8YhsmBoZIBriJmsJs)y+P-"
    "*8?&)BOJQt_qpHfEPym+nm<T+MhIMRiL1*kx<x$ZC~^67JPkE_9we^CZ9Y;wX<2I<H@l}bpZ=sY$A(tQPR2HOVJ};X9@d$BQ$bG>"
    "41xs$0|?uPK}BSN)Kq@GO<AHA6`uW^*~Oe+vKv~tt&nq0>F;NwkjVNb@J!c2p>0P-_hT)v_%j=_t&p&GXz59o2eXAgmKmR<BwWnR"
    "tEg|us!R?3dHC7v=6J!vDt%HRmgTWLTnJm03D86EThbMW*Aa42--h<Z#-R4&clFwL*q$wQ^1<s`HUZszrv%rY;i}B-I+J|AR85>z"
    "-_skc+;=35!f6u(_tXYWH8%GM00L{WbTFjQbxE(W@XgUJ2G^!B!m9E~a$Mj6rNH!ulMhIUsi#yN<pE~lzvcy5V|d5n1*~xA4!X-?"
    "I1ApJt;B61!kG02fyMA?0-v7WWVC%o^bvMg3baNN{iLlH?Vcnd5BsXgi6Vm4Ue^Vg;n<(E0g1TDI1Tt+>@piNZZz-Fr=+3R-LG|X"
    "xe1Ab!cvoO2vJ?WDaUH#35^F$&DWwGJHFf#y3F%gLWq)6k53dvvp>Uhrh(Q+RwP*>V~aSgN=33{j8%m`tg?q9EfW?xz@iMWQs?mK"
    "p)*t?L!tw+X64t<G>RZ!Lf9C5ytR;iHfQDhpvK+RJIlpP6Q_7NwgP?yy=fWqSO$eM8RA8RLW@p7HK#E~?hCfw7%_;V@?V(qh;mwY"
    "ir|LYTU%>VnQbY1|8NI6qtfi!v(UVuQ4$Oc3bWT%zAw;XW?Kl$CZp?3>NfO{l*SO8X)^J~f7LXPJF2}7n~8aC7vP8hjtTXHPDbg)"
    "Q5L`4RR}iB;C`<XXfxgihgih=NRmTGa0FhLVyp3l$G5d>uLm2d*feo;f2+8z;Qt6NO2#Jv5vtpl`FXSE&4*d9lO*IUK`zS?A=Lk<"
    "{3wHqT8PY3F7GTZBfjoy8bH|lAwLs2STdN7fb->7E<_gN1E@Gbz^mI`UjMWDJU1wk_E#Ac*xN6r{8ZaMXjgeflAMI4#_8y+w}1S5"
    "o_IJlDa2hX4<zE=+DROERoe~hQU`_XG|&Ir9degYloHzs9|!JL!|#MLschqayw;R18k;dw<Rq()Tkoywn~PlJ@A9LOVgRw%=z*ay"
    "KK;p^&nXq2(BBDjHgtCSLGY`Wgdg&bEB)Aygkf+A;lompPS<WP3J=DvI~q{ifrNcQ83kWd;;?5D>~F$0D_Agr{3*Gu9EDmxn0N)<"
    "Z^Pe$xPdv7SW7)wztyX8cs*G!@A9=+I?sJkZmPvzJlI?yhW&!$V|7vXipm0906Fu*p+&#iI~#r3ACO%n6Ek=#QGl78nTg2frNH}T"
    "nGjCfLGxv1s@K_dH?Robu~)*`eOy%z^315T@l^H9E-}&CGFj5OW}MuKITZ9?@4$Ai`e6@s44(Y17&pjb9p#zSr=_Y7K>4slwVN;B"
    "bFPLeE99BuCC#1-_HSC&o@}B!ugf{DIKkPht7mYw&CV9-3Z>6xcm9c&k##Te-X(^-9eF@juj?A^@NdIB)(5f%au0~G$YDBl*~7cl"
    "5pgmvy1FP0sC-w~2+5_?$Zcp1%P`o)7}%WIbq##+e;D|t**3GDa0#Xvu=t%DrYmumW>?8ileU?hO3pdopsKoS`=>Qr%5xzTG+k)$"
    "mLrZsxaV?gE{O!-S>%;UVm)Ar;9smZ`l`E!0R4{2L)`B2s_!B2U*u`{f6HiwDfzfs=;{X#<Tm%E)nZ#K)iQ~7NTT7eSggcv1Hct8"
    "fX(XZL3Y<7Kv)mcm<bJ_6K5?emZHO#%S??bQ*8O9N#5YxC7Z376&JO+-+${xqsIEXwCf^Qo*>=DmKKqG`^9unT!WTT)4t;qFtq?X"
    "r&9NxN_!bB;%yp)Lm9A3+j3JhY9;K}r`AmNeUIX1l#}7qPe@LrJ<mIWD%#Vgt>$`w+ob~+p?eYNJ3OdkHqJ|WPc3<%RW&$L5^3ek"
    "jdy(id7l`O9<wgK<!Ti933}st4<!+7*sJYyUKQaOj-PnFfRVLOBT$_S?w8Q?1N}C4FIHxZp}slHSgP5V5^T3^aF~Zb`UPp<5)pkE"
    "vqvl@R1$CX(SIHQ$JYA-D^VVhqTBdL-z7`WSIbe$0mLbpIvLKi_N7wkCu>PM`0>6vAX&RN9thaLR1+ju8&Vt`J-_^#*B#r9cM)>!"
    "wi|5h3{(>MGaR*X$8_K&P)n_Eq;MgcfbQi?$7gZ5>B!^(5w+2<YNWG)<CqGCE)<`j>i_{Z8=@FAf+3&B##^x{RM8NrKD4UXA7QWG"
    "FoSq)dL^Zq5vvi3u+DE|2XalRNJ8Q7ztd?B-HKsu%P^6~rz!L_Y)Yh}G*~BU1@-t>n9ePc3Xc&`n*GFds))EKW5EnL_F}NI2{<=J"
    "foUS~2<fn!EAt-C55_5|(UCocG(n#ZU4wRLS(N(ttAzH8<!3w;c5SV%FIKbRzOC$8bEr}*j0~i)eeoF+YnL+>qwbelW+r`r5?&jD"
    "n9DwDYD8+in^af--Mg|3g+C{D2vwcIrF_-F_9f}Qhk`A1b2^!CZ6E+<9$)rMPh8MtfDEt~G*?1+f*Jjv^Td*g9z&aYv?*rmTl)=v"
    "mLPUyOhaidGzk$=2wmMo1>CTa>yEEejlzmb^RuRVsvg60nKCzaFeFEJ-SI5Vd%tj-O8Y=&`>|_EMeIA3tOH;o#xyM>q3I;{3+azc"
    ")J)BZz`TZ(zE;E$coxO?ZC-x74e3R_@aj=cbhTd%2BL;evo}m$@KuhnmN;YX*v#N)JBOwdgH)13nQ4!pU+!8k)PsIdYvStG4&b@9"
    "a(eu>mVUB$KSYOnbHoo~m)S9%s?Uc5_+n1?EqhTYB|un3{8$_Ypj!OFr%n{75*Cyjtk`{T2f9zsOuT`ul!Hz^7NPlTH-_Q;J;OUF"
    "x2a*ST)u$7ISUmEX*~V7G3udN8-^eR%)N4N+Fd@PR`0*5w<%~QO9(5=YS2Z{9Y0{Do+L*-HX;EGWS4IuN^b6Dr-_{Snk$7KRdWpI"
    "(mns9u1umQ%%x9Bn$$Q~Oh#A0))mS`SWeEWW~jp1>kQdIg{2#IB(vJZ<vx%Y(#)(<IiGpmu&h=*edqM|QRhVeL1dFG%_YluZM=gQ"
    "NCW$eZMTY$ea|DJ_p7y@PjC+f+}#=!NR9z2gVPE$Yw|A5BWY$%kRaNR^!V{kiof#|)%~@msjfiwJ*MO=c`Bo^EcyzoOgOn|s)#Zg"
    "q3#lwAGJ~SS)3W{H6cxg$^1m>Gy%SP)>ueVZx_kDRjcA56J?F5!LwqX457=3Tg?`WG>Dt)tW|HI{h10&t5vG1dca2)jhf-Hnn9(M"
    "i18g{m?GWnh5kxL<gt;cbewmzJJM*#ui5+4ESiZ?%|Gjs)Mkaz;v=#%j~q;rDMu<8xIXp=Oa>sWe7>jw?BP*9!QO~2+Y<)?iA{<)"
    "83x@g@AnzYQ+c*eJBTp(TvAw4wji07=mK_qC%XAFi38y^mNjQ;$rfV$as-z%yz>Z$#*T)@Ndv9Z^%d9r_>g+(YbZURTQJ1zVR~Ca"
    "lVn3TV=mBe3<h%|n0ugU-ozmCiF#!1V3)_d4Gbv}tly!C<x@IYW2t}NnvFj``V{_E4t_3}?~uBt6_xm|1bmJKCGU3Ks)WX6hGZ=4"
    "@FS^Xs^>0{1AZ-By_=O?iRRTC=1AZx=N@h&=&gIai(Bs5NKSAgahOpA%l?XBrqI0``*Z;??ApB6<%#Z2>3nR7aN=`_grBal{KFfk"
    "2at#IO)j#GI#kcHkg)%+sK8BOs+|}%Uu7%fx?V8x9B;hFUk{6mJzH~OprNFfYZn%Jlmt^_jh*I=UmI@}NB*o`Y4&STn#|oIx^vR*"
    "-P%-L=&&ge(Kk3RG{fQ*9&4s$=8D<g0&Nr;hHK^(gl<qQN=?1;RCLl83D>dQCgaN6lUFAZ4y{)Uq=e0jUhuKiLuGMvxaNp9@ZxAt"
    "D37BxFP$C}g;n4(ZDp$u<Ui(8T1_CtvN-cY<m-)&2}4I8;yj}G=ab*j_mHV4DxZ>A>l>$=W@)m7bE2zQ{UMII1=;N?f7T3mV*bv{"
    "`oJ-?!>-5C+nZvY%9ryl-l}`~*m9c3^84{2N>U0nn6A8I4K4Yvwk}}d*~x0vd7XN=zkXOilI(V6IryUZ|MgH+c2~E$7}$@1A=jQ5"
    "r#~z-z^r$$DYk3&IS`)Uv>G}hNZJ~~XlUzlW=Ny7t%^oD&F6McwuDU1eHGb~8YdA}(;_wUG15?~fO<=_+^J$!+>oL+i6b+v`)|1Q"
    "uwj2h{MPQen9F=FlX{*+UUT3zEmH?n)X=LGe2Sgz^Ee7AB2`648N9q-k2VU^DJG3XolQVlxFj(PTv`P(RVRzLk3(|q{68Z~riG(s"
    "-(#0;NmabQ*W_xx&|yH4FdHK}eZHm!zJ~F<VUhUqinPxS2;s+(P1^~kx1^BA8lCTu11v6wBHCpS_eXE?Hwh9W8Kh$i#jYP(3nXmt"
    "wv^W@9tY?u^uyYgtZ?dB!L(8SzKhCO&^hg{idTuGSjM44levDja2GEk=YZS>`iV465tbHhnp>8J`$(zlm`I!naWxBX1vD0x{rsg8"
    "o7h}`Vhci}5oMLnLx&!(7?;me`8uavXM~$ro(Gf3y`s$5e!Efmxm>6=$$Qp?&b`>PmzB^jl0hWwn?CUn;4B#qsQ*+!=CHsTJ4@^S"
    "xujzVMn9I(f^BhTHndq%8><nA7KMD#UN5IajZU&=`E8Czg3-t+tahD2U(9^!<hBb~t-Jj6EQ^@Rr0|S8mgWQXx%u7)P1Ske3Sj$("
    "0hOSR99i_fyx3-YD0g6xC#GD!q&j`ZGAy}K=us@sSY`J@Uy`M;qwn3`9Fj-CBYkEwG1yw0xj|Z1hqld>euNeem9!K+eHNWl^P#@B"
    "iGLA9dn0B!4I$o3wnenqkcS1k4*lj6CIWq>*hWw)1?VdaoR_ZjN;jW7ct~#~;?nK#yi;gX_c2pouYU~y2O5!`L>wb3X#We1Ony)R"
    "_!R;#6{}Z&2F8;j8Ico4NI(a(SDx5OZVP*)f=RhdN*7~>x#(sT5Ak)y7lDvpJ&v2MI=Ra6v(=4s;vf|{a=2<6jxa_J@)IzhwGt`^"
    "cNc9%Z4wM+7{LkioTy?DkhU4*PT2q<T0F@AS+td6G<L<A3(Dkin-IV4Ck<#+q|N_akeVwp8VxT|0iz~l$P`QGzKDA_7iColR)o+O"
    "yrO?IRvlmUGTEmBm}VMvf?~A+6eIvDdhjEOxA?8Ixpy<$G_~Gegsw)4G-%{EHg2J>1>0zQx)r(+hnAGBRO+}G<}!Ux5WV_(9$OWf"
    "%h`L}LHeae3+6W-VU3Sl-qY(Svre_Rn(2B+{Y`0<=paIvsAbxC-$e|WK?3+ZrCQ??81KZ-+gs?*6MO~-fOqOg{xd}BtkuBJ_WP1a"
    "j-*TwGUs+pogUFu`ChGKPMkN*ja<TQRSH+sxwk=6Ikpt@jesY0Qs0L%itV!=Um^f@BI+`j7<(&GZF4H=Kuz7*Kns~{gtldVVW!YH"
    "6slZ8!6T2WGFz-1+K^{F2u)A2j7e!^JkAM(QiVhAP>vs403RMW%U$^+GLsh<Li&+7U&qXQESqAo$R*e8Kxn&R>p<uPspPcpYYpWC"
    "%pZ6?=L{RN$x_8E(Pn3FHx;{>%>4@2l1CRj@L8oG#tzMLelC6Hw*1#V4!H61n<eCM6z)Px=<V=OFtCBu#Y48Do*Cxz*+37`AprMP"
    "u12~Kt1J}j+hwWOG5QJR(x3p~Z{A>u<>n?R-?T9<BIZri_(iIWH5ZAyz*Ag&0O$f&{TVZdDsO-`fzxg(L%?3({U2UVN(*6H8;pV#"
    "CDQ#whksa-yb`*0Fb%(9GP++h{)y{G8p;{5i`S3`xAIS5S>a^LF-x?=IAf<D%Kp4qC37CVRvC6C6DQffv&UjIN<ME}huf6vNC%~x"
    "N;UZ!VXS4A^^<hpo!)7VC8Js9e)qBMKTr<q`lE51)T6aGrv)V?9XBI9ajCc3@JMhH_*rWwm3f?mr#=7ZM-qeLuin1IZ>h%U@Hzd#"
    "$W9JoESW(F9{aR;e6Vs%d=49_10<Hbdwg??3BxkpPxt6#9J6-_ua<H-j0^egsW~n7oIM+UhtB<Er9dhA9|~W31da_U`fW*;`*&aP"
    "#iWz&ATZufC`kY@SdA)q7@nbgOnzs|F2e#7VORYWHELI##Be7Y+{3rwulaSBq_%O{G<ndCNlzl}d6+^OLw2(YVQ~CuzWyhu4BWJl"
    "dUeR7vj98xL&Ojyi3t0B+%zwEV)PN7Q`1!wtL#@@l3<3L6TJ0`qT(TPEXOe8*EYy$$O>grw0MZI(xe!t|4Ri@-XQfVs*ob{Fc$NP"
    "c@H&}YU%#yuMNAZk6$giVNP}6&w9Q@lu;;axm-Y);f8O{!R9HbuXdXKR(youmdYy+xrL_EE(wF(><(46Apy%i^sumLxjf57Qc3yU"
    ";aqn7ch945dbmrCy(>AO<sf<SM*Z0XA|$$!%@Fx$37>#OAPbGAyAG<~lPF67PSWRC&<WEaW_#J-i@pm`r+$STuaza9(`CNUkn5Eg"
    "%K;PYqN5>ZE#EU5p-~`J6}y1N8H_SJpM{MjXuoqL5^%>)a^r;BA}0oPfIXwR$OXM9?x445h-%f!=U&xT+JF1(lu(qNTAwu4lNZv9"
    "&qi)C8LJH!hNvONW{pHOOht%HfOKwO$yE~Kz@P&oiXI>rgi2HInw_anVj{ie^s+SzYbpURS&z0l>8cHMNj*RgLxAZL1<^haZLoV{"
    "V&M|C%F#Me0+6?){ci<4N`Q2{lX?s}vdCa9!en~Ay+}ITwcRFz-W^8vm?3R>N)*L}0gU}m?68Q(^JJp{Dx)JC43gMV@X=TD<k7b+"
    "&VNjWW?4fj;t9ppo!ZFIhl1C1+`zRBh><9FE}W=d>NmyCV}D44Wh@6F9dACv!yLFVhL%;O)$>M_l9hn)1Ln>|>S>&U9i)yR#&un^"
    "1Si{7(G`GnoXW%OEkoMup<a@_-vgjNmfS5rm|j^8j|vv0Xl1<VsEPi1mBY;R!r}Y#>IfE&Z5#o>g5uGKcc_f#Sp})fhCym0Kia6t"
    "{Y)2|n%ayB^g}=l>@K~=6Suk~YapPEGEbzC5?#e3RKb8bh$sysg2a}7#C(+(f<Yt2X<<JcaYwRkc+@K;ro$@|l`zoDR-20qtjdSc"
    "e1$b&syEU=96)?aNQA|i`0kolkQ!|@W2#;_PMnM#7*^DVbg9A)tH2y;SpX3dV6!T4b@8rWJgLQvN)N<6azVc9Mx^{RsL)-YXquFC"
    "LSB+bQ7!3}TNbFNfjYwrfoJ#J8C?<;AJ&=eb|gjPp?I7Qqp;uJp@Jry)xF}v!F8g?t)^;55$F@zURn~Oi+CXY=|0DTG($;oPu~`L"
    "`@k+HzfC^f>HESYO||xPWEW30HRJTNTF#l6@zCA`M;|$LC4LRx<GY*Wa8+mStU8yEI4rNWk<lBA?U(Rz(5paKmcxr=#|sCG5g5)D"
    ";A4qQ+(RLZOaCg!^JFi{g0e<S7h3Qd^FBwVFleAn^=8|69R)+#g$x<u#;bT)4|!zaz*{wn-!^?L8Q#FmR1;w+NZ&x%OOWF`Go1wQ"
    "JMk=;$qUE=QS(P>Q4$Z<Y7sG2Ixb$sa>&%1)`=(C{atT#nq7YXrN7%95>FLSLdM7Brn*Jv*Rmuxx-JRB0M$K<;GDs`v1X;clqDq>"
    "e~-IMShG#^egF{Vfx1T*rI>Jsj3;D%p>^*7Z?x!{okls&|30jc>t_sq!y}u!Ht|g}j~Nh@klF*8bCUpb3>uN8wmR?_;`h1`A8DpM"
    "qS5*a&J^)|YNM{)wJBF!blHg$nR#1=bLfY}SI`P4ozCE}Aw7df#*~ubQwR$#1`4T|e8V?0p<-Nn(QkIC+8sLj=y%wQNxGvLr3u=?"
    "RGIEb>|HhUCl9y>8gXGG<En~IdENrLHDN+d7eAkekQh9siK1vwdx<bpi>p!t+f4YI)+8Jb8gx>S%aTY|Ps{T;)q=YOaTbuDfmOte"
    "oQ0&?bP88yUMK!v^Ya3)US#bVGu9F<jUX75yE<52nzDM2Gmby{czZIUWI@WJ+=`~VzwtJ-IdZKH?_ov(7Z2O;-?Ju2J8Z$)#A=u%"
    ")u+~gEj{X2lPG>)^`crB(QY=OOGtSdo^rY3h-xb)pZnme{(rGaRN#`b>sV|g{LT<nW}wXNF4aV*$He6*u5gMXL}<lW?2Z^e<njbm"
    "4#B}2y)9Pk5^i~{e68C})h7v4+$>rW2v01O-$aZ~ZCnc0`+fU;g8sv!{sK{xyvZUpzggaCj!GaMF}Xv7y@U~V(IC6nS7Q=x^U56e"
    "2OZXgz?U;SM4!26{=cgpnz+gC{U})}Yzb|ysKR1S1T{)KQ`{SXGvv-l-z#v1<=!&<uauhJy@AI0z7|S&Ung?tsRn%VJra-UzEi($"
    "+5MT=e&3#*Oz}`yl3Puauo(;dd@hH?D4`-bhbvBRgCx*MLX5;@*+@Q?p=+!Kte-@Lxhs)CvC5Zw$`5a$RBD3rQ?@Ph(fvH_zHe^x"
    "VuREpnSkCP1u(-_aXg%`0r7QB%w<aJ(d;<x+;BM=QT*gSQzFxF88(9@LNy8_qyT*kqLp&=@1KDFTns)mY@D3H<L*VCv1W>kD)~;E"
    "Yxwqoq|aH^%ep(jfZk^*E^9qb*KbV;Y|sq~=-1uqiMJ{vL1?=eI77YzbrNaFMpf|)@yozX%P8%t?X$_;eA*fO>YVW!(>4$J6|e&d"
    "J-QSOIq9Weqe(d9FsS?9L1V>L#?<c@n}?+KFJAA&+nfc@P9=&2_o378Ub_GI4^<>^fQG#|myw*jZ;28mor@tOyA=*B|6B6)SVjCY"
    "KLK5Otd_Fqi~uVf@#Kh?b;_&lN>LpQ<sl#0tYqspoJL+Tx~lUM4IoUO<T-98+CDZwsHwXYjoVN7tA^Qe!@=u%_*;vMkc!KSE}glK"
    "Jn-q^1|{dQoKuSM6O@WFG>1K=yG+w{pRg~SPAI*ho|X-9=mGQ!a(ut^I@fG|>TuG$_v(gUEdBaD<qy^`6s{T1?8@nIlb14+A|09P"
    "qiMiw`=$40d(zVwQ@6Ug`k<;lCC?3lX6i29Y2|4XJ`xE&$)TP}lJP0LT6Q)mfB;^&c(WutvmE@ruJjY}wUm=d*<u}k1A}n#R1$)l"
    "UTXHy`Z<h5nD%HZDt7$J*G;Z#QMs654hf|g%}FMqaa9cN$IxFry7)Rs=)G+>(<oxkqUk=!&t8kaSSI@*0r6Akfa7&2Qbv?Uc7;Qa"
    "%%CSRKcy<!0K~~-!EQPfDzLWp&mqTF@V61s#CsV|QI(GJre@&+6FI9rqP`flEM=4Lj~h1Vk=l=h1|G7HSg}l@5`c43AayA%itxns"
    "Pr;b{n|A>7l}l3U7ujHq8+R&VzeLF@%k%Ul_795dG$PmaNEFeTu~u&lU_y9?%)bpL;<H-rm(v8UnCC<OH()*v>OeC??Zf5?y_Dd^"
    "w{IQhso{aH&6$-`1rI0Qdlj9%8TtgfMprrn`M<QuVJjl6a)%8TUM4-=#wI<<-w6G$T}gwSD0m>7WvBs*GabN1yzj4Q^Utv}z4acQ"
    "py1EIf|;%p4MTEpI0l?U2Ng%AhLhcQt~8_W9`|x#jxL6V5v<r78fv;O$P@_FRsJleW5@dfhW<FZ6?hrIG&Mc*kh+&IeDmh~))htX"
    "Azv|bcVO-It_Y31>IL3$daz!&mC>;O=lrZ%E;|%5Cnpgt?7OLwH3a^SRO?>9o8}0v$v>Nm6u^rYDi}$i!|8<!<16i*MHWsF3@Mjp"
    "3^G-nR3O^$KIIx622Y&Y&4!**qE?x)UFYZ0a=`KE)B3P3DpMp{U_oV#DW-ZC)QS#h4OG!v1zyyNDS(pvWu`8nfviemVEie7shb`{"
    "JT1RNeAp#r7T&jRGzt+PNVCdXoi@Sdtc|l{1+Gr#A^JNL<YzaBN$^;#&y1h<7-2>8%oYDWD7N8%MYJ;cbm>p^cypjL+5@$V7%!(q"
    "FhY>KC4R<@_U1xk-t8qYDHw}B$j19X8UYrL8~Sc(X`aa^oLzdZyU!@a-pQA{B`BOn-nx?YhK?7@e!km>e6XXoG*>Jt?>$u}!N4aq"
    "9S96%+UVdE2rT=kFQr(*%BiZ}%76cC_2zTz)!NrK0v8XNu$Mlf|G;qfY*#uyi9BO}V>AN=gBU!T=;L`i@vLWQkSsC|=dj6TeNLx^"
    "ad-E26SRTE^*A;jW%(fu7(Y7h8AfGnBuiQ(Qn^JbT?d&y6n}<B@G*Fc1(Yrqeeqaz1`%ivKN1VIyjffv)u9@R3#e?PF+Xff`99{&"
    "16Ii%G5ST>n`hI*2wo?%>RHa^N{~U0P;rPj><$CYe-Es15N}lzGdbXhn(W;g*<Bn{XapsAd5y=?5QoWCnR)+0q<8>?XR0W!uF@3}"
    "Q3*h|O%eCmuCp~rjFMx<pSgo=wA*8yN0E3{8?_-v6+F$^oNHj-sy$$<h>-5F`iA162iYX_)MDH^BW8u6Vu(<+9^|?OR)sqi)AL(I"
    "T>SA-s@|)f77Gc`ln<iJW9`Pv$B<39q4x)O^s>thi}p?pia>ZqvN#Jrhs1q=VXvU8mx=}=1+f}-R%X^)mpVl|G&64eBhNiO?2O+r"
    "bD45vIZIgQ!PK=-h5U4%RgIsYnP{<iU+H$gx3jSOOFcuhN!GtNg!flEJcX1JJhYRKA2)=%g2#hKEkF;eCb~5Vv`L_RX-)1^=?dw}"
    "^(}#yo;WmAk?o_fO*QGYue(y|R=ue32AN-+%?c%3GW>lL<&k<MH?4n=t|jKo^_!mr;bhzKMu~rEBM^a67f%)WQjyPGp5b_?6Z}7@"
    "Q(BO|YBk6bz&&*N=FTP<k`b~kXSoVKzp8x(H}HTqKyaE^M(OczirwmD>392JM}nwpNCBWL?%Ehpt9g2a;IQc=65|Y|+5ERD;JyH$"
    "_S-#ojoH+mPP%`3`Q_=+y0Vo<FWorsL*&<4?=<QiMJ`pqtL<ExUcfhReLl^76$vdpyw}VH6<THHEZ1mi(kLDt`wA<7{S$Y7*5~CQ"
    "QG@b`I57K!;r&Gl?DnqcHYEToGLyn~D0WsKi-bxcYUp2wSZ=UBKDj>^wsJSzp;Ef1&dZZ%5zq%i|3_4F>Fu)Rig9}0V*8~t=kJU2"
    "jZ=zLKCUDaBl0+=ApAq@w#%A_kJi-=!Gc{L^D6_!+`+-J8er>B&Crfd)e3SUinv|<V_rNmlrtQ%dH5%@FC8F-prO{4>+MzhFrSOL"
    "omzx6TDTOk*ICEIpl_geWTOGE6D4z;!vNt!ryU>Fk{1X}H>xEGn+2rr*umY@6ot#+q!HW2(e_r2(+~0Eh);OYPNL7a>3Gz|7u@)q"
    "PTgf#7=m!l^oRi<M^u?B<7;<Fe6)`D(ys8<xF{X}p4(!JWKRx$08=eV0(R_nHnmLUlg~{X`L**koI!JTOF<ykFm%GUyXiYs4SN9G"
    "9HbZ-q#s<t{h#b6(1tw=iTGcBtQ9}Tm3|Q@=TeHgZf31x_)*v#4CJGve;7!^^+@Pj*r!QQIM@(*{zrwU1BM<Py4Hd}#|#Z0Pr_eI"
    "i^ofkB7j`|2Bx5I&}n<7r>qpS?I>ks9U5Qtgd7kpw9v!Q#YkerZP+)ooIg`$`&$QbpXDhK-aCDn2+oEocKj%2J7g-w4ErrUhUGN5"
    "hVBbOoc>)e`#+yYjqq&{e(*xQVQQhl1`imOwaB|qyXG;k!K_k4$a7^#1%YhBdInXD?H~za9*@O@`(rEILzDVZ-q;{vPH&-|a8^`o"
    "*B>O4Oe1lFC;qXzrjV4W)5%xP3?!W3iHtm$9zsVLw(xLw;PALZ&|$k<s*t1LqsVv8((q-`*5AVRa;y{Z&^PFVET2%;lYLuQ@fx(6"
    "*}Zt|jICs(TX=pLkf8MD_=E$66^x9M8Pg^lQu4fiMtnSO<rXzhq=@?R`as7ln_an(uo;UW{K*{<Av70Ei!c-CGPQ1>BE^Z@4eU)H"
    "L3kiC_#TXbWf`o&7RKsO1YVnGfybsTIBc+){+WnGd7&rth3gui7bv$m{lbi-a5+UB06;&6U@Y3Q02$9?Y&41)HL{@QI=cBJs<G@K"
    "`Z48|mL&!g@S>$<Za9|dPuMJV96t;MjNJ*LUcsLn$oJJc04UabaZ!T^SBM5S;teQ2mMTs%2R4_m3kTpBCd<dg)D}|i?H<tOw_NyN"
    "+c4TR?u0D6##J9WKD@r9QuC1><2IVE`x-{TLW2Y(hFts9Uef#Qe=8K7Kh4kxRa&w*T>^RAQnY-<IVlCeIX~M;=O0zOG#0E|-mIUc"
    "vbF-1GvEgWtW#ijmY4+=N-CCyxTiZ?1>7Fec8R&yoArx8%B~!3D3F7)4Ihi<s>y$<zae^}JtImcZVR@s=AyX3LeDfwHeraGODSB5"
    "zoSZ$uixZaPVc#e1z3qhDBTKpKj>xO{B&BL#cBn4k=%eFHDhfGnj?pC0q5oX7u}v=n?0deyl|yAHtAr!jl7d=$_jn_HOKOaexTmL"
    "K6>j_cqo-)As~3c6)cp>g&I0foWf+(=g<u3RBf*oSAaNOrtry^=4Wp$0&{V@v3-2sp}!R4P>d}6<^nW-8m{F0y3xY~NSl7ke4$cO"
    "QV0>Ds8I+LG7p}N4+hONU*pJKJ{FAhieLmDAB_?_1`;MpI_hedoVQ2{DonZOIg|~LhM8HT*4X)m)E{Yk60n@SLS5gbctcC!t<iF_"
    "QIewV45ZZ+W-4?9(Fn(RvG?au-&3^|J)XdRz;1-pOqUn;)IX~~80Xc}JV%6-IV>sI7%8Iwhe&eO^qElC%DsbCsLzz%Q^HN&*VJ*k"
    ";EwraJCyv@?GHcnwD@~P7DI8gWtLV%RN4E-GF3Y^*)58vSQlm59?cq^E{~ZuIk6S!3T?8cEzIvRS4HQ(jwZ1whfGZ97%xiv2a&fv"
    "yCkFuH1~+aCu36#lBlXhRsvN*{Y`B(2i`#XHCgl|jKn&r9lH}r^3)s!<=y|@5(Hqb#~}f&W3mjD#Xgdar7pKMUw!PhczMm#i|>6="
    "`AV<$T01=Ex6G}*&yL8QR9^4=Uo<qkkK5zc0@8x(G;VMNFqWnInE_jAaCYf(sb66xe=hfkufgR|pemx(Ky>I`UBQDFTC3`O$CP|L"
    "OB<6`fmR?}COAbQwjFpFoq2Fk8Mb2Re_z&*Go?*_3Y8`pshW5#C~a0`c;AV7Zm4jGrNp_)J^Blchp41>6DLyIZMjY)5mN#tnp-6w"
    "0Fk3FcierO_8;JsJwDxn%G!u~8kXw{^$lrCmpoH3`fl@Pp%#j>qTxERQ^f?=@8RBE`@_|XrRb(F;JO!C@DA@O+kh(1ABPBv{;H;t"
    "9LA6dg7$I5*heQOWc(<rxDg_?Afxa;h5YG?S(2-W*Eq0<QyZF!=9edD>&a<Ohd~foTpQH<!BXbumfn?u?^o1Sqe2Xx>j06Be`zub"
    "Of{#xSkj2C3f85KCq>LH7#=h-lxJK%v8h69DGJkS7pU&IsQNFV%@Ln0EG2>U)|wvA%E;;|F(n$BMn|K}HYJoB+1MIl0i)B>K8?Y6"
    "?wM{=fh@{2H!vGLZGr(`>Rf=P6b154_-sKk6l|@!#U{0Lm4)m4E6W?tI5sb=DP2{|yV;GuCKu<u^rZm;CjKq#KD(Xog_DOQ@d+-!"
    "$~NZVP*|1rRHR=sF795jp3(1gb%S2FUp1hv3Ob|oOdEpS&GBG0HrVBFOz4@)>sP*e+n&Lr9JeOAD&rc*zlR?E@<*4#T|6ct<CQS%"
    "nvEWBg<Lsi2paD{mS<Zx<>AT$rZ>)CUaR`#$!H*K>)$5Y=VK<^X-+umSN&Ghcn9ua`@ftyuQ2Vx$$W%@d=-+!|D(PJ_GEOXo^zH&"
    "t|&9zJP$^R%;iKvH)bGYvfmTCI8WXM0ydVzmh=am#<pV1sXyKG`64oIy~faynH$<IVoRKEF=oC2=QKCbxYnfD9Uk>r?8!u5b*vR)"
    "39h&vD&T0i?oPM3S2w;motQ|R=Pp*A4wPFFd)+y_P@1rZ_`Trk9}wqFIH^H<xjSo}zW9rjcGdgVdcs~y^%Kp7i&`o*3vMEGxjgPJ"
    "7r_O=_{EXnd_vwg6KVi>BBA~9)`^)FTj9p!70I-9Q%Yr$;$y{5pMbjGxa~|Cs#=8Xq%qP7qeM^{1L18J6eT&Ck<#J6+<01_H%}OB"
    "xe65ZUP7U9cyUjsCY_x*BGgKv{}=3+iVJ2%#7wTn9^v-nDB4R>1rn~P;54v~{W!<?2+!<HZHMhwm}Cus28Dz5yK_m(7Ew6zHD85*"
    "T!Ep=N^(h{>Qg#~a+;}l-6FY2y%>$4tKMFDS;Nonz6La%4OEM+r?yd@cku0nB&5<@OhVBf_EYY2;d$eT9$;AAp#gN(B%R52Q7CY)"
    "N*p<y?(+xT??=rWG~WY>sKs>g0Qb5&`9yVA9`~JE87Q9X&)nl)(}98CKjTz|FufE-VUGrWOB=t3ll`gl7cRT%Md~T9@GsU5T0^54"
    "`LGH-A;d3Pd$5hY?Rm<<+`2o0J^GF*c8N}c{GC%p88O0Y^G=!JeV*a1sB-%SyS&`!$*f`1os<MM4>yLx7qTkYq&LEingRWU2CN1E"
    "TAHfJ0?8`o13+rUc*WaNjRtY95c2e{#-^;VooUac69PfL&9b2?q~jpmQ6b<<%lKL=0dhcvt^8AQT|QJ>aV|keYBRe-4$l(viN_eA"
    "85!N}dXxKw886&G8|^d9(F2oM@%hRD^9I@j9*R=|EAaD8Gnzj}Jqk~62k8B5!833wAL1MRnM&2Onf>@~jla!V0$IBaq+!utrem-G"
    "&=IKpqKgiE?|D2aSI41+;f`#_dASz><noL)$%yAgmPr?zoo`l6n4eWcorzxb<(<n6|M=^FKT3z98yV6{e7+D=-?I`*+Gc{n`Oj*x"
    "#pVK=PMmIdN^s~p27G~0Bxyh-%rSV-a#&(YZ%}DCNg?}6xM?(WiNGMxU>bi*t48xyDC5j$7597~1q{a&nHF4Rw>}g(A5EOXuK!d?"
    "nY+yd%edH2W0|y~+3F^pg;`A8Hb@%yn{AVNo>1mO7+G8a#h`0-X$QQ+d2I?j{tHaB;&BDI(649?`X*4*kF8fcKE9K+aF>vKHBF7t"
    "iQoyvMWa!<^j#g+gUDxnHe*oZFh)WG?xbpzO#i6|LjX?oeYj<T=mTuAPn>U~Z(>xR3@WeC@e&9XFGfe>6&fkaJvzya(2+E1lL`9="
    "BqYXGjsyXmePdN0U(NJ%wSIZ7mC~hn`=pZX{h(Zr38BeS5BFtzYdbd9LzMr?DN(lRBDG%yohfA~iilHtPvCVwK?E-*dL^?_wV1%C"
    "14A<*r!0e7;`mZwDevaA%xOha7-sc@LQAksiu)Ngp?1rx5U@O~7QOKGr$At{a~`{o=lwsUue5OB_`2q*21TTFQ%}dV1l-W?)vb@~"
    "BGPa~z_BBg#@A}ZU$}XAq){QNuA9G3VDaNvxn)IqGqI#q8rUe*mK6mhV+jdyYW3TRhxg*;MpZmv0s|-ZU0I?##SpHsmj52rSA)(W"
    "bCSn}y%t_j)|!`6w<N9%4|?9)qGH|3sS%6Ci<euOEzh_BoY(&IbZffV2(T&Xeh=y}z=3yxdFHy1?Zv<<to36)8ELyL9eq)2O<+MO"
    "s+U@)@;0!iB!j*>F0S?6tyVqRWHH#DwW*wk<MAR|A&~Sf236#7|2pPmJ1il=1`~7SDVtUE+t{pstgLi-hr10X>);V%;*puIUhWww"
    "sn*J`2+E?XqTi?A7Fx@pXO4vY2RUh(M9CI3x^x+@60LLxMOHQ50ed7I;N)}?Kft^7?~%3wu&ZlV#Fy6FZEtORqer%|7aME-Wfh3<"
    "!m+QdXLIs6v+J8vk@2CZSbVMQW~ny6>L%Ttz$qe6pUtoqV9tq!;&C-s00000prLw>ZHlpD00D~s1b~2m0RR913#)}06c;-%0{{R3"
    "00dcD"
)

B10_XZ_B85 = (
    "{Wp48S^xk9=GL@E0stWa8~^|S5YJf5-~;~vs9gX60G{Z&TN)|p?|#f%1r`S|d(_}$Q<^TrAz=bs0?1-kOISGmEZ3uhy2@HQj*V?="
    "hHmKfJUvg$e<t4MEsW-c^klig+;^>dNq3+MTvdDcJnw5Ql=0&l-6`F!EDa0y$j5vT=x|Ks8-NBqg;{F`5*2}|@72PRr}myr`YYl0"
    "hFRc=$T2|4Dvo<eKdT5CG|a9A;~sf6hj@S}w!*!gyxWf_Wo-Ze<f(@q8HieB00G1SfCvBpOhyKmvBYQl0ssI200dcD"
)


def _load_table(blob: str, expected_len: int, expected_sha256: str) -> bytes:
    raw = lzma.decompress(base64.b85decode(blob.encode("ascii")))
    assert len(raw) == expected_len, f"length {len(raw)} != {expected_len}"
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == expected_sha256, f"sha256 {digest} != {expected_sha256}"
    assert max(raw) < W, "offset out of range 0..2"
    return raw


PRIMARY = _load_table(PRIMARY_XZ_B85, N_WIN, PRIMARY_SHA256)
B10 = _load_table(B10_XZ_B85, MID_10, B10_SHA256)


def _sec10(seq10) -> int:
    """Secondary offset in {0, 1, 2} from the 10-bit MSB-first minimum mask of a 10-tuple."""
    m2 = min(seq10)
    code = 0
    for ch in seq10:
        code = (code << 1) | (ch == m2)
    return B10[code]


def f(window) -> int:
    """Select a zero-based 19-mer offset in {0, 1, 2} for any 21-letter window over an ordered alphabet."""
    assert len(window) == ELL, f"expected length {ELL}, got {len(window)}"
    m = min(window)
    u = 0
    for ch in window:
        u = (u << 1) | (ch == m)
    if u == ALT_B:
        return _sec10(window[1::2])
    if u == ALT_A:
        b_left = _sec10(window[0:20:2])
        b_right = _sec10(window[2:22:2])
        return int(b_left != 1) + int(b_right == 1)
    if u == FOLLOW_U:
        return int(_sec10(window[1:20:2]) == 1)
    return PRIMARY[u]


def necklace_bound(q: int, n: int = N, w: int = W) -> int:
    """Exact Kille et al. (2024) mandatory charge lower bound sum_{p | n} M_q(p) * ceil(p / w)."""
    primitive = {}
    total = 0
    for p in range(1, n + 1):
        if n % p == 0:
            primitive[p] = q**p - sum(primitive[d] for d in primitive if p % d == 0)
            orbits, rem = divmod(primitive[p], p)
            assert rem == 0
            total += orbits * ((p + w - 1) // w)
    return total


def check_dna_interior_histogram() -> list[int]:
    """Pass 1: Exact 20-letter shared-interior partition over all 4^22 DNA contexts (no orbit reduction)."""
    L = N - 2          # 20
    H = 1 << L         # 1,048,576
    special_b = frozenset((ALT_A, ALT_A >> 1, (ALT_A >> 1) - 1))

    weights = []
    for s in range(L + 1):
        row = [0] * 9
        for m in range(4):
            dm = (3 - m) ** s
            if dm == 0:
                continue
            cats = (m, 1, 3 - m)
            for i in range(3):
                for j in range(3):
                    row[i * 3 + j] += dm * cats[i] * cats[j]
        weights.append(tuple(row))

    hist = [0, 0, 0, 0]
    ordinary_interiors = 0
    p_tbl = PRIMARY

    for B in range(1, H):
        if B in special_b:
            continue
        s = L - B.bit_count()
        ordinary_interiors += sum((3 - m) ** s for m in range(4))
        row = weights[s]
        u0, u1, u2 = H, H + B, B
        v0, v1, v2 = 1, 2 * B + 1, 2 * B
        assert (
            u0 not in SPECIAL_WIN and u1 not in SPECIAL_WIN and u2 not in SPECIAL_WIN
            and v0 not in SPECIAL_WIN and v1 not in SPECIAL_WIN and v2 not in SPECIAL_WIN
        )
        us = (p_tbl[u0], p_tbl[u1], p_tbl[u2])
        vs = (p_tbl[v0], p_tbl[v1], p_tbl[v2])
        for i in range(3):
            pu = us[i]
            base_i = i * 3
            for j in range(3):
                wt = row[base_i + j]
                if wt:
                    jmp = 1 + vs[j] - pu
                    assert 0 <= jmp <= W
                    hist[jmp] += wt

    # Enumerate all 299,344 special 20-letter DNA interiors individually with weight 1 via f(window)
    alph = "ACGT"
    special_interiors = 0
    for B in sorted(special_b):
        unmarked_pos = [idx for idx in range(L) if not ((B >> (L - 1 - idx)) & 1)]
        k_unm = len(unmarked_pos)
        for m in range(3):
            hi_alph = alph[m + 1:]
            template = [alph[m]] * L
            for fill in itertools.product(hi_alph, repeat=k_unm):
                for pos, ch in zip(unmarked_pos, fill):
                    template[pos] = ch
                mid_s = "".join(template)
                special_interiors += 1
                f_pre = (f("A" + mid_s), f("C" + mid_s), f("G" + mid_s), f("T" + mid_s))
                f_suf = (f(mid_s + "A"), f(mid_s + "C"), f(mid_s + "G"), f(mid_s + "T"))
                for pu in f_pre:
                    for pv in f_suf:
                        jmp = 1 + pv - pu
                        assert 0 <= jmp <= W
                        hist[jmp] += 1

    assert ordinary_interiors == 1_099_511_328_432
    assert special_interiors == 299_344
    assert ordinary_interiors + special_interiors == 4**L
    assert sum(hist) == 4**N
    assert sum(j * hist[j] for j in range(W + 1)) == 4**N
    assert hist == [11_195_027_482_806, 379_309_746_442, 840_670_147_530, 5_177_178_667_638]
    assert sum(hist[1:]) == necklace_bound(4, N, W)
    return hist


def check_universal_alphabet_census() -> None:
    """Pass 2: Exact mask census proving attainment of g_q(3, 19) for EVERY finite ordered alphabet q >= 1."""
    assert B10[512] == 2 and B10[1] == 2
    unk = frozenset((0, ALT_A, ALT_B, FOLLOW_U))
    seen = [0] * N
    paid = [0] * N

    for x in range(1, 2 * N_WIN):
        u, v = x >> 1, x & (N_WIN - 1)
        if (u, v) in ((ALT_A, ALT_B), (ALT_B, ALT_A)):
            continue
        if u == ALT_A and v == FOLLOW_U:
            # Paired by 1-step rotation on W_0 with (ALT_A >> 1 -> ALT_A):
            # [1 <= A] + [A <= [A == 2]] = [A in {1,2}] + [A == 0] == 1 for all A in {0,1,2}.
            charge = 0
        elif u == (ALT_A >> 1) and v == ALT_A:
            assert PRIMARY[u] == 1
            charge = 1
        elif v == FOLLOW_U:
            assert PRIMARY[u] == 0
            charge = 1
        elif u == FOLLOW_U:
            assert PRIMARY[v] in (1, 2)
            charge = 1
        elif u in unk:
            assert PRIMARY[v] == 2
            charge = 1
        elif v in unk:
            assert PRIMARY[u] == 0
            charge = 1
        else:
            jmp = 1 + PRIMARY[v] - PRIMARY[u]
            assert 0 <= jmp <= W
            charge = int(jmp > 0)
        r = N - x.bit_count()
        seen[r] += 1
        paid[r] += charge

    assert seen == [comb(N, r) - 2 * (r == H_HALF) for r in range(N)]

    seen2 = [0] * H_HALF
    paid2 = [0] * H_HALF
    # Single-secondary-minimum pair (x == 1 and x == 1024) incident to the same 10-tuple output t in {0,1,2}
    for t in range(W):
        a1 = int(t != 1) + int(B10[1] == 1)
        a1024 = int(B10[512] != 1) + int(t == 1)
        assert (a1024 == 2) == (t == 1)
        assert t <= a1 + 1 and a1 <= B10[1] + 1
        assert B10[512] <= a1024 + 1 and a1024 <= t + 1
        c_pair = int(t <= a1) + int(a1 <= B10[1]) + int(B10[512] <= a1024) + int(a1024 <= t)
        assert c_pair == 2
    seen2[H_HALF - 1] += 4
    paid2[H_HALF - 1] += 2

    for x in range(1, 2 * MID_10):
        if x in (1, MID_10):
            continue
        u10, v10 = x >> 1, x & (MID_10 - 1)
        assert u10 > 0 and v10 > 0
        bu, bv = B10[u10], B10[v10]
        a_val = int(bu != 1) + int(bv == 1)
        assert (a_val == 2) == (bv == 1)
        assert a_val <= bv + 1 and bu <= a_val + 1
        r = H_HALF - x.bit_count()
        seen2[r] += 2
        paid2[r] += int(a_val <= bv) + int(bu <= a_val)

    assert seen2 == [2 * comb(H_HALF, r) for r in range(H_HALF)]

    # Agreement of two degree-22 polynomials in q across 23 distinct points q = 1..23 proves equality for all q >= 1
    for q in range(1, N + 2):
        mult = [sum(b**r for b in range(q)) for r in range(N)]
        mult2 = [sum((q - 1 - b) * (b**r) for b in range(q - 1)) for r in range(H_HALF)]
        tot_seen = sum(x * y for x, y in zip(seen, mult)) + sum(x * y for x, y in zip(seen2, mult2))
        tot_paid = sum(x * y for x, y in zip(paid, mult)) + sum(x * y for x, y in zip(paid2, mult2))
        assert tot_seen == q**N
        assert tot_paid == necklace_bound(q, N, W)


def check_direct_orbits() -> None:
    """Pass 3: Direct circular evaluation of f(window) across periods 1, 2, 11, and 22 (DNA & q=5)."""
    test_words = [
        ("A" * 22, 1),
        ("T" * 22, 1),
        ("AC" * 11, 2),
        ("GT" * 11, 2),
        ("ACGTTGCAAAC" * 2, 11),
        ("CATGCTAGCTA" * 2, 11),
        ("AC" * 10 + "CC", 22),          # 1-flip W_0 hitting ALT_A and FOLLOW_U
        ("CA" * 10 + "AA", 22),          # 1-flip W_1 hitting ALT_B
        ("AC" * 9 + "CCCC", 22),         # 4-zero run hitting mask 699,048
        ("T" * 21 + "A", 22),            # single global minimum
        ("ACGTACGTACGTACGTACGTAG", 22),
        ((0, 1, 2, 3, 4, 0, 2, 4, 1, 3, 2) * 2, 11),
        ((0, 4) * 10 + (3, 2), 22),
    ]
    for word, period in test_words:
        doubled = word + word
        offs = [f(doubled[i : i + ELL]) for i in range(period)]
        assert all(0 <= o < W for o in offs)
        jumps = [1 + offs[(i + 1) % period] - offs[i] for i in range(period)]
        assert all(0 <= j <= W for j in jumps)
        assert sum(jumps) == period
        assert sum(j > 0 for j in jumps) == (period + W - 1) // W


def main() -> None:
    hist = check_dna_interior_histogram()
    check_universal_alphabet_census()
    check_direct_orbits()
    charged = sum(hist[1:])
    total = 4**N
    density = Fraction(charged, total)
    assert density == Fraction(3_198_579_280_805, 8_796_093_022_208)
    print(json.dumps({
        "w": W,
        "k": K,
        "dna_contexts": total,
        "dna_charged": charged,
        "dna_jump_histogram": hist,
        "exact_density": str(density),
    }))
    print(json.dumps({"interval": [str(density), str(density)]}))


if __name__ == "__main__":
    main()
