"""Exact optimal DNA forward sampling scheme for (w, k) = (9, 10).

Attains the Kille et al. (2024) necklace lower bound
g_4(9, 10) = (4 + 3 * (4^19 - 4) / 19) / 4^19 = 678152731 / 4294967296
over all 4^19 = 274,877,906,944 DNA contexts of length 19.

Builds on the binary least-letter lift method of sobrien032-5 (#46),
bjquinn-1 (#407, (8, 9)), and mrcoven94-1 (#423, (4, 13)), extending
exact optimality to the next prime context length w + k = 19.
"""
import base64
from fractions import Fraction
import hashlib
import json
import lzma

W = 9
K = 10
P = W + K          # 19 (prime)
L = P - 1          # 18
MASK = (1 << L) - 1
TABLE_SHA256 = "8d8c5e4bd105e1b6a527b3ba4a7b3937e15ad0fe2bfd09f486d11a1e2a767c2f"

_TABLE_B85 = (
    "{Wp48S^xk9=GL@E0stWa8~^|S5YJf5<NyCKnq2?@f>d=M6#umrTWYd`6k$R+U!ds~WU)~w)-"
    "m2=BgiTQ60sven3IwSq7n3sS!96vs{bWOi-SpGB%G`1elp4N@*}e8Mn~2<VB^)Jv!61$@HQJrzLa"
    "oF^jk9vyjXhSFe{bXiv(mPidiTHZxOe>Ek)AkDY!P;v%?ChsBBD3@8D?IVjX*(_U#}nH%__J^qB$"
    "Z5mSQa!zf!oMBQRXGR(U7dLcpYdhf$Yqtm<H`z8+vw{^7BajyI#4f9X;4AG*LxUI(vjg5%YEyznu"
    "`~iC<>YdUzyr<>s*I?a$W>77UfrR?Oop;l77{XY5i7@u(l!kKqq7noNAJu>I^jG=I<YrEb2<&#Fj"
    "lmoANzD&?o}VGhx1C8SSBV=j2rr)rU6=)KXXLJUyhx&Rp@~r^VQKYXCy?61r)Mf=7WxSehPX9@Fw"
    "Upw72iiRfTXjg?&=an)6*^;yqMq&(Tq&7!*tNImPhjJYIaw8VzO=Wp=YOc+GMW|wt7MI5w24pnDr"
    "f)d55d&g0|p6PbB7HdPvDM%d;uN$il2|((xy|!^e3(_t>fEhSE;8F88xqL2Gg72}mI{DXRep`q*J"
    "CzWCQAP!ygdLQ<;PM8OfRu2sgE7c!l=i-P~{XS#&quN4V32x4s#d`sE03+o{bzn9dkxC~b7NLAG-"
    "0#>I;$mE6Rjud{(nL3u`nxi1bcTfH^syc|dL+rIWNl4xGdJryM6Iv@ds~nvOTF6wSqFc4pthv};T"
    "GoU)s?+JJ`SLJd&z*+dK4^BnTCDKb%xkwKU$0!HT^PZ|MqIaty#kkQ84xa6oEu|NxHD5rkk07*=z"
    "~`Rn5kC7jp2WYRsmEOfs=t+4@ol7TS)Cd-"
    "|NiLnGlqFpl?>ts^q+34~Fsrd(?#whVadxgEXV_H}q?|3ZMja`pQVHsWw68KRIhFoH{eE7@L1g3D"
    "|t)6<=v%KN#-sT!AGR0nUDv#8cGyjeEqCmv>(PzdL~}vv}Xiw(<CL6-"
    "qQ!MYQ;T_EKKjLp71#Iq+!da-"
    "j`SJeF8D3c}MD6z$j}7@U4>&hN1bFA_g&_NKXTvl#xyIr_5bSBj3bE2AZPeN+sMPf5TqBYK(E&lG"
    "EO!{6FV8VcR+(eFTjKpRdT*#j0Tj;CftLU@monGNjTpFNz0Di(zfo<R6&u@WLTm3sv={Gq1WKe0p"
    "*5anV6>Sf2-R7%PfOPbw~Xr%K}AG_>4j=vP-v>kXGOpNb3(4%%MFz%AL1&~wsR-"
    "V+CB``(Lwh6iy&Q`yWeB92C3j3&rO;kNF5Cap`RmHIL4IzMYyG(x}2o;DuXoBJRm7PC{6<cxrYcv"
    "jAUP~rqiLXA6x;lQ~lWauDrvmpAoEJ)Xd(C=%1~6lvTofa$03vb++v*$v_)`M(duET>vbWjw>@$+"
    "-@!HOhjwJ13&IG9ZASb~Ir^k#9kI@F&jGLuseUgYF`K~Gr&4j=HUu_JjYpJ)f!KwgE@KH?U^=dO4"
    "tsf&|M<7K6i#uFef0*riCW>vueW+<~(7sihH`>Lhx}-0Fe%%}<Z$cJvV4bGG762Gg7&F-"
    "bobc$y<Nb6%`@{xLvZ@e3^zZRDamgG{eN7JMaUn~$=<LOX&m(S{Xb%$O6~>15181%humW%bRT{#+"
    "SGlQO%{1*UK)vv}?#?}VDY|~jEP8*84>`2A!~|&`H6k9#1yD<xHmgO$s7ot+2kNT|QARKj$|c&Mw"
    "J37;VXs(@2+}b_H}9`#o622iT>6dSl;gR|ZHASh%OLq{hXB5ckL(MGi%-"
    "OPdsD1xrloyW%t_}&U_I+;$RKfBYyC6>4#HC;%$to{eMtMj3H?GNy6c@raI`+QJJj5I)Tb#6H$0%"
    "H2r`0SUQ}btK}s_*NK~J!@5TsOrZPhdEVV=`bB4QZ!AmIzRaM*0Eyg%UNE;SE#P(It)UH+5x=SP*"
    "T#dXfhx~FldV?A3#IN`(<5FA^fQ|i0k0Okeo<LQ~1q7WG2&6odI?Ky7v!n0K9P7C7pqVRFY&d8A8"
    "ZhpY;KXd6>KBKaW3FS)33dH8^;XS$fv+Iw!u40fK2q4~`ZrhQMyV|<33cbF&cZS--"
    "p6URqq%4EUEz?-Zsk1%5^FP6^!x3bx)Db(BxALD@e`7*m>MS-CyY>@U-"
    "sTTGlPVF<zHSkjL7J9iF%7zJC87AGFG5ugC0qn{a4#5g2tu3npTM7+W_DhW2<3>R+oW20fJyJq4S"
    ";S<Gd#mMSF9l-N@WE?Fsrgn;Fbo=c{cb4q!>+SFlBZWa9-4N*CIr(@3OuRJPl+`Q`W%GyN-"
    "z*w+e}?w3&?vfpvmGkmWB{PNtq?8y&=>rx7?X4$BMY}dU8g`$7h?*s+NCjUQdpT`xGItl|(cVG?k"
    "Ji4-"
    "kw2c;gEc%o{qK%)9TO&gY0jNO@_Av=!ug5<;?<=TbBDjSfR7WE9``{}IHx&xUt2DL~pyB55NvV;g"
    "(L`vjXScT+qJAc_R8Jy4h-4{z$q?(adWhBQCx4Ym=^J}L<*&CyvnVk-"
    "6^%3@Xt|UlcrZe4%~$n})AApL8~u;!dtcK)+a*~WFs`BcFwFSe)<3fdR6~)aCDWVNeAJk4P+Ju5T"
    "{v-"
    "<>$JI)q;rPE1V8Z&enU^+{z#K8j;YaX*o6XqAt8ahPn<~*b_l+=A66)L1cp9x^uS%Nj~5^~P(s)z"
    "K!e7mEl1}8sDOe9if4tqtbG8#WL|>6INO@?niwI3Y%vX5ils#B&N&3a-"
    "XSphNO)x~qMKVPzJY2E<ZCRNLJ3v9Y`QJ`<?gBjP1_o~^G+|L0%JQC8qmcqeniOpe(oNx;4{BFa8"
    "0C=7jW-"
    "E=}SL}zlFobt*`5kZ;X$tCv8c=fa+Cs?fR4j{TL7c{(nW{wH~aborpUd@``tx*HF9)dbBf2CZ4n<"
    "y2~fNE)H}I)R0*%XFNk|1`0_^wZ0`^u{+M*uX8J%AJlnqwe68{3^!~V>HB-"
    "!f#jouUu&P1llE6S(Lxs4`(GhOUcFzCV&BMuTnBd?_?Or+`kc66UFA4q%q;U6qQLKu0{@!y(Lr+A"
    "$tW`}BR>DQ+SbEMyBTVtjiO#L3s~y2x_b3DVy*Ta7*>$?G@_{wJQZIyrEztej9AQ~r{k`k^^XlVo"
    "@!eIRsX!OFcccRG#xyB>+G`s_aLJ>b!9RkdUHnv<y#D75p7aR{gl`$dZdkZJz$~>g09=NzSKRvYL"
    "zFw?U7>;klCP?tX|kQPSd=p$1i-"
    "X<<*c&RUxR`(gmo>J=@IxL$`2}`BlEZoGPJ{#c{E3dED<<RUYCj;n>alx*;YxsU%saDapau=(0CY"
    "e64;w1ssFE$UdcYy2;ra+TE@$jtz=}Flz>+aIi{O&VuZoZk5>$nrl~<7}Qdvc@wAD?m(>vzm*isa"
    ";N=C&gLJF7Cw?lmOWff0o1_pbTkKSS3<N(y0^db8zgv<X%PC88B<f{b(B(P{L|`wwts>$W4kWAn|"
    "`w3>6nTp3<VYlwGJ*y1`FTR9-6J%m*mk2OjAM5qR059w{36~6ekcZ21KDdjZ4OQjb&0LhsWx-PIT"
    "fv9vQN7{l#kGQNJ=rK_tGu$j2Yy51vBG%ZrJwvZ*9`<_sFfip)l7qt{4M?m@Y|mNmt=i0(^)Wb~1"
    "W#-QK@z=nZBm(h*Os&ux6VN1aFP~%fXg1rXO{VC8O<d#FcFw=8(()D8V2=w-"
    "vlyu~y2$u1>QEeL0?ICZ=M-kRGo`<Ch{q=;SWId@FaVX!V|1~t+ePS0cQQL-Ft~X>tTmoGh_5;Kj"
    "TILdi+BJGFF$2rMoH^m9xJLseN&HabW}5E<bmd`()`d3`l@q2#iJB4H==EEz0r#DZ2kXL%il_qps"
    "0r2Y?J+pQ92#1p9bX4VS2C2d6}$?^!mb$*!y4UwgV_F=Hh%42UT4BX)vS$dhlQ**i*WfW%d+o3n?"
    "GPKg{Da!M~6FykB80eu=|ci#aTZu2HcXLKW#A;t}NBiQ{q&vyQFRO&j8exYyuyuE6*?&Bw(VnMW="
    "r~r$_t$z#crBlm^6EqT+l($`5}qNxxny2D^K<XzwAkHs>=x5&w5Ux`bA|<SJ`x>}l&qHoj6cT-"
    "`YSt5TF$3Oo8k%Bi+`b~vRg8==eZkFBVpgU<=84wGS<fTjnRM5BM_$wM<jTzRjmGxJ*uRP#2kSm4"
    "`uiQ|Nt)MWsL{zO(0dJF{fGl_@4yG&_{3(5D=?;Rjehk;#q@U0X55m`*Dw*t57LL*c5+n#yNxe_X"
    "TFh<k6N5HLSmR-"
    "~;r$nd1{RS}L_cUV0`FjRW`33xZ=MnzZjKSLUti6|5yrKVc^5H}lUDhDqrGa8V<S--rYk@>u(VpJ"
    "Q8=nD5)#Z(L?Lc|MN^=dLqu_0DG_Iach+rE*P5`c#c5EzP=1+(9WEOY@;Y+h4&`doAYr5;T17iez"
    ">F;>Dmc$Ulx@PFBUZ9dIt!)OTtVuLrNneDU;#siD3}^TD!#N!@QH2y8?Gv#`(|AfM@5{d-"
    "zI(&p57+9cLuWA$<+>z<zI}17a+E%vE_HN8TylMbej(QP1ObCHL9nJn2DI*E`)y`!+)4vdr`<#Hu"
    "INHyHY?p)G@TExD4Jl!q`w-"
    "TQR~B5SCKUYu56{5hn$4_ZbBa+(=+f5Bnv2Rbq_QS;rIDK((M3lAUc@J{B44lNabc%8Ee))Stip@"
    "4^-"
    "5D)c7lhT#(Hu62$>k3eGmFVyQH<{rf{E8gU|JDeA%z4?zKa){>i>l9<`Bb?4fQ(+LRN3z#j$aG3&"
    "-9k+C|Qf!8gUXtp{USeN#0^bE5{-"
    "gig&`dea&;W)JZLCy$Yi<hJqY9Iu%$uB;F;A<?$SKZYv;ot=5SrsFXyV6gQ}~>-"
    "8Ce^Ij@~_wxDKW^2h|7qKu$HG6o34r#ubVXoe|9x%PJ2yMp2wp^!rv0(0sCp^C02~dFbQL@{t7S("
    "sR?E18~!|V&q+G0FHa5mn<U<a#TQSx^YS|0j9m}S{mTGa_DC+;JN7q1zTRyLhlF23M*VB(O7u`&`"
    "u1ypSkp*_9MCoJ_si%YiRZU(B6cS+58A!OIgN46OV&_Q73<Cv|NI~A99#cSQSA+6#tUeR6{zt{(!"
    "nM0-"
    "96tY8Y@RhMUr9bR)K4*e}V1Yj;qOnKZTzfVRmH`1ARnsbxj?rhNdVm7lZ~nz=#{Y2ySOXGIGBWl}"
    "0Rj<QZ}@WoGB11egh-EY*CeURvo8I&M-"
    "@6fVJVn|z040ouYuKO(H6vt^PsPR#{YcK~Vjqk3qE+L{yabGHOdvv%LLnWX9ncBJH?72<*u37f;t"
    "+12i8B~K+0d?&V2f=#sXMf?Z;cUvnr4c44I8)U}<}6qiKM+NerKi=}hK_@{voOg7X=L6MfC<Sm%)"
    "G(P6q1C9>*xr_@G<R#it!nj1Ylxz<=tOYGMfx=F<)wzJ2H~ZEg@2_K2U6xLYG??`<+ghu9N2Xsjy"
    "0DMSMmC_nb#*ytBc0T?_ITId}u)98=G(7Fc+nh+@scqIm|C)kdCY$*pxVrMH_MMK@C4)U!F~?~uf"
    "BDgVb^@_dG%KyS;$6%W`t%ix+wmW9N18Y+3(gT+{ss*|!SzHbRgm|)^?8?TR2&>2><&DCHSle74f"
    ">s%)QstNQ=HeZe<y?(x4=r4qGwqw#T>G^rjypY^5{f;$eD|}C|RFJnDcih%VV5cRyD-sFHF(tnBN"
    "tB8Df6HGp8WPldGbeU#V!K_Zl-_{-"
    "04XDbDLuD~!w{(`%V147iWM3ii#&wf`}kS$raa<dsdl40S?>IVp7O1E?|PgxJ^dF;<dwn$3Rn4@+"
    "WRm5m4^b7A1Qh(rk=pBU=&i;%q8~s1@r`l^+Li3#nuG4wwPKiS5{71c4^qeV8`s^YY8A56c;xEQC"
    "84%^WLlThp)(KIt-"
    "}^y9&<{atW&`3Wt<ARGVbP7OmSSW>J}kwpX%2XHq#EkH~UmGcLJZHj>M6#?{PU^DywaL3uG4M=*g"
    "<qKGRi!UlUa!Mjx)lg!l%?A9@zyTNhP!JxF7G%#(t+{NRye*Jk>fjyv^)CFCkivcIY54l7xIE$?o"
    "wXJNtA*a)~CD6yVzWL27@kX~);=xQUPjSwze`j_m{tVt`C<Zr9vF9Q&8h)NWvr0XtGsys(fY4Xuy"
    "V(CRtV@lCTi^H=yZD-dYrqA$(WsG_d@pSiiQ17=P!Q;!K9S`ZN|gUxb|$JetGrdUrP4RM`gyH;;u"
    "~&Zqb#aqzAa$ZZx9IP+5kdfltw?`s`uWMnp?l?bz3c(`sY-"
    "!2_XPk^r0)8VV$ayB_^hEk*RW`jnY9HsVD|I$Hds}YQ6G?0}$JzP8Yvu3ARa7a-7$CX5$N3=WO<-"
    "ct|MTQTgtcY2}CokncJ7S0B_vr+pM!Qgo?-"
    "`XeWy;syi6sP;;wffdWY^|ovMzZ^Mt`|Qm1^#jr@JsQ2{`X#A%B^lST?*)WT8n`E+Ea>c2@SIxL?"
    "G8*$yaLk0m>2;n&Re&Z%wAjK%oPLu4_P>;^P(F^jGiKB!=U@k$xnj~DqUvB=*15OZA9XaJBnS$#6"
    "OuC07^WWZ~NFyT8s!v4waEQVbq$E|2(~7Ip%nUO-"
    "4uWH|ypLCnt!L;^RWnn3=>)0_YJK#2C>;6Td?sHit(D(}lp_$<MP3GkL+zIb|L3f)p$Wk{y(bxMR"
    "PJ)4h#2(%{38Ai>xdGUItG+KxAuQP(zQ`0`GpA$!P#RVDgdo#n>K2?ba?2SbK9)^_ew2RPQpQXV<"
    "=|6Am~5mQf?cl<@}y-Gv$Vo@iRa9fEPyQd`nv252WeKDqO9nQC)JlG)pMn-tG31r(-=X($t=+~E-"
    ";Te5@kwaO9bs$WpAYead|7?kSR_@$Jj94q>EXw5zn?zSgby`-"
    "^`F%}5$)=xYvoa_Xa3wnIPju1g)z?a_H8(~ZQEtST?$RrM>IzCmp2)tf{t=dSeJ%huq{jTNuM^>g"
    "a0)@_%{FZxN|1~sO3&>^<8%#sK)f=b0I&lX{4gD}Uh3~vVEW=df5c)KRY+=^lo$$m*S3s0A^AILG"
    "zg94<jghEhJtO)v{yWOdm>>5!cX{lWS|E`L{pXSHh<EbH0^NIlE5ygL}y3b^O6?>HFz%};$8oE4!"
    "JGJ{vqHQs(=<NC*g}E*~YEvJ7-6kXP0bw<-D|@0+l1{D`L$*e==LC0#zj5oU>`6^5$+infZF|{F-"
    "&LZDK<k5x8B6tytx`t~~lEs(<M6tJ<r2sDW=PYFge+W{JtXD(ATZ4+2OEkF4F0Qr^hKa(lF#i(V4"
    "7?_K^4W6`j@4w(JhdgDjg4N9F7GBIys9}Di(_I&Z|bChLwR<Vv^MTfP2<%z(#Di3eG>Exc+&1PR#"
    "Er}j|L@EzO%UNqAg02zeCKJ>Z$42Z%8y(7>OS~eaf*M@hUoK@s#g`Fop+G-5-"
    "V*~vWwk(H5m}?5r#N$^3*w}(=&=CRbvzCGXtVFS-"
    "T}hioQ5tMV<pje!uW)RigE)068FcPLb}%#yE4tA!W2Y9QqPy+HQ=27(kF<uZQWw*qg9v1xO&9nCL"
    ">(^YO5iLi&`4`Oh6Twr<^$|J4*BoONN`?Gwk$VlX~pvN#8QmnnA;A;JX{ih<HqmOg;zLB;6J+ilb"
    "x@jsY8lqC>0li6ARP70zIQx)WVX9#cF1!?G|~UrttNQ96OV5&=slvTx*N|8?wd-"
    "_(EV_GthDEw_QKcAl)tzskBpP@iiD=zF~qU8_EIiLtAhNg-MNDY{UX%Fb@&0s1X$HVwGTIDADmXS"
    "TEq?NPquG&PO*o$u<*+<3e6PX$EpW0P+8!J^zSJDA9f3w8tE9vR4=?*=j-"
    "HbyEbj)B$#US>Z<Q%V2`{HXu7*eB`+``i)wCHFazGoWb;V<YC%4u2;2OmlI9&K3#J3ggl1IW~X-"
    ")DB`8l5Qqb);*!wS(gKCQ<n9$hocGfmszWRPV7P4WSdOqBV}Y_jR;C|V@mJ;kf<;y4IW8Qd7G|1x"
    "w!tlG}%YXb;o*R5?^LR($H*UF_1xOw4=NhwA?;6+4C6s^adY&4iw<+xb<$AZs@LKG&V<zD=8!k1="
    "~|@W-(Qk{*}4U^-_xS`CksKx1cjGHbkFid8mc_tMf(z+L(ZY-"
    "|JmL=&=8jGJo^e)q?pW<n4i+=PW%mW&CYB0|6RgRw(Y^&HdM}yj>E**(t^Iok^)GJD)YA=S(;CK>"
    "ls|C+ep8#D?DTgwo3SEJgS?`#q_F(^-R_wl#`j9Hz)L;tiv$@E%67UrUdLT_A@-"
    "OY%rc@@e0gia&lprBx=DQrt^dc`UVuh@FB~4XxfX^{t_wcD7WJ17th$gR5P@B(phGk@*}@@(daWy"
    "-IFYIFXB>z*i5<A}8SKR8Q~#MuneDCUM_lTy&$wrcx3RPMQJumIZr9U7)WE5J`4IxpWPIZ;VFwnr"
    "S(|cs~MxV^C;o73swz(2#O2`4u6%Ez6#?E1yKM*`(A@3|7o3?~MsVs6(ivg_?x~W;5|bSx?{quUM"
    "|r8E3!B_mGUZ${G&zmBH^DS9ZArVnh;2kUKY<817$I52Tn{CA?Z#YqT#iPum!Zj_(fsp?bY&u|u`"
    "H(k?^1-<9BOpKCEk1vG6w$4W3w$}w53*Z-"
    "T~`$Wofql6l0lQ9M+kacRavUIzO$p2~kKlZYkF0R%$FID0H_O4>5;CcuQLRBgt+THIn<=SoeYu&-"
    "`k#a@|Zd6oIslGiXb0+xUGO6g~@^M`l0b8X#E0j!Ss;o+v+KuWpkLya8%Wd8<OLvVzU0(BKhrUyf"
    "JA0+lY`IFEE|O9DYZ)%_EzXkx2Z9wWv8%j=x@uaD1w%zB36nGfW78d*I-GqE_iqAeC-Mv7KcKbJO"
    "FB^8_e^7f+{64sOa7U)=mLru;*o2$gD#C3Cw<_%j@0d7u_XW%AT4WCi;7Rnr92qHwumdDRk~C&n9"
    "Cdl+0U_sIYvr^$bUaX9I$DOhw!~`gyv{MukvT7zHYFUaFSP1O^acW#`Fc3Gc3NsA^h7|_<X6e5a%"
    "FTi%@}9V1o&#plcVe=VmaJhJN5UuQG#`upzK4?fKp-IF~BH?igSJ3|T)Evqxhw9w&|tKSVc43xq2"
    "YVPe`CI8}R$^-"
    "g1}#Qp@!+dXkersGz(<Qa#ZkIPb1tG_T>y<9k+sEmNtN});y;T3}`e&;dtL?jmlpdkQxz{3l&<yo"
    "g{s1Lu1<_Hwfo0_H{;SF=)(45JQ(y7l!FOhOqHO}>F87zf!F$k?u7PnDmtHM>%9^bgAJm1w2m_91"
    "MsI985!<n+lsPGN*$B}JbU-PqmOMS`Qu&ozwoNU5z-q9Xn{Qc-zmjixJ`1R;_&2rFe#jRmn?3A<Q"
    "!i>MhHJU}{Hm!2cG$?xnK$t3MY$XW3+2WS_CRn$yO#j1GeRsGz`F<G;*c0_5O@Qrdt3pUx-"
    "@$T{EqPW7T!Q&V<EJ%FvW-Gj?gbt{Wst*C+s55cw(ueE$J|!L*3*29=znmBX!<a7Bj=Xjd!OYy=I"
    "F!Q1zT^D7st{aifV%GXl$@VinrghHkvSNtB+!(a9luQ`~uhB>3;OCT{o&tnYj3KCqP-"
    "?&vXz%F_y#=hD(JgV0NY_;X6#S1o7?VgxIBOx6)t^Iwzf*?T$WFjv@I<PLj6~(opI3DfVGN)P^1B"
    "Lq-Ex#lCph3SQ4+=r4f`2tu)DGrc}H+u0ny4_?AddVx9(%Rw~)!7R@@VUztyr5dIgJJb`Q?|3UXV"
    "gWu{N9F?;wl3kMyAH8q$0Iv~jIb4(xxW3((_Rer2m?`g7}x(Yrz%rOSl(9Mu9^io8P8cj6ZE<reg"
    "KBInd_xBole2UZDM1?`r2Fhf^j5k8*`$hd&@{*rX0xSpfsor$(V+SrynV4OiErD9X)XxwY{%>#a9"
    "0;D{9z3Tp_NVbxvU-ee{bFQ-capx@!z0EE@#8g-"
    "VWn`dN(_YLONmGHh}D2&{?bu~VdrOm+ku3|Fl3Gs_ez#WitSVSf8V3U2e*KI&;gY-"
    "J7}5w`ZY!~uME-"
    "K?W<d=p&SmjzkVeO{k3FPZ3N<iqnf3#x01&H|2|^o~)C#|!j60iIQjwuYONP}{^gig+`w;au_)iU"
    "1PS^r$70Ip1)t=iF;^@{;NsvW@QWe_1~)#S4jlS3{gKNxC68b-"
    "=_bnBIuwlJ0`sV2i+GGsAK{(t7yoe$B|J;j?8F-"
    "~Q=oSd0I4(oDSpG+%4=B&9jlu@1cV7|wsU$#psfbIfcWhOdZExCNm-"
    "2P(P`;m|D*bXHEVqr|lI*h)6sps-ndiat>iH)OG{XN*+3EXan)s=H4uzE;c;%ZY5=kSJbFQ=ep4="
    "Z>Q3<{Z`WGAN&hN?vk03}Yb2M0Y4Lv}lF7Ndq0Kw0Nt{ZLH9fu_!ba)#QA@CQ1(2)=_|&GS_o=sv"
    "qSqrD0?+oBTKNo8PB5z#!TL%AGup#`<f2Bt@6>`Gqj^W5cFet?+|m1_nl?OBx2i<{c*)`<Ao2h;;"
    "4`JG-QQLI;HGzS`ObD(paD-G)X8Kkz<|3qk}af-siq27PXVNyY$bRwJsoj+`q}M_j-kWqvsq;s(?"
    "}V`w9^S2=doe{p!)M3by;k^X6RXD6%^x&bOs@-"
    "AFw!_pYChRxtWUh$k>p(4E<8)ft()v|64`X#ibuXhdyuaKp!^JIy*q@UEGpwbq7FeRn4?(9u%>1Q"
    "yE3wVxGX%S7JdDw}gbzW8fZpE&psNEjzsiiM$3M~`Y0%hw*{C}<Y-tzY-dQ|fM=afu5=XOHHIRo3"
    "X13MtEU@Uy?3M}^D;<_sUdkV1JpZ5x><%vo+*lr)}YYyEzk_kaNEb4QNh_MJVpRD0{PuLu9)g?ri"
    "rIylnDW*1S+<(Sh`;vU^>*(v~<Xxc3RIV|$iPsrE+P@vp45*|W9mMJfm;5B>P(CNhC=D3AF11QKK"
    "L2F%*#&$iMFP=YH)>zB7ZzO#So{o6((_|}yVPNY6h&q%hHH6asB<nW#F)vHNStg5do8Ef{*m}vrx"
    "M<mSp0a3a2$4WV6%s@`z#W_6`sbO<^8Hp{aDgpe#pV+{z3b|eixPKmC3b}phod?qPH5ADBkSz6?w"
    "A8bI(hmXp1AbHGwtAzhoz@cER`NR1wwrFoe`~bVQk?LpjUI(##vBRhJ8gN0KOmbs|me;7{(_V<48"
    "56gg=3RY_9ob;7IR98tf@DW??|kcJu4g>#2|6@cliD5I}Vg%FwWn~z+-"
    "|IdR?6cM11t~6<?v{D3D3pyHboDZJpLTi>yJz)fC=;xtPArrGd3L>LuUn>Qa%h^VeN^oY~(~f(!m"
    "MPV@!NO6)m`6)*(vHw6O6j+!IIGPXM0~jmDZzvH7D}wC(drkcG#Rqbr(8T1s<WQvTq-"
    "B@AA`JIF(sp_!=FTIKvm(x-"
    "cQv+71MQJO(4W+h_9xOAs4A8oz*XF3EYhC1#zAG(R{4+5B6TVr7?M{77HOb^PCU8^9l{45RM`;+q"
    "8?iZ4^_Npc4SBQ;bRV#24uHln4li#_!VB*x89bl8ZV!KN1f0&1nY$Ov{DfIL<IR8}n3i#h%O;FGO"
    "YVb8oUy<vh#hIQvKzw)a`<cO#TsR~hZm(mx-"
    "m;II7fj&%x{V_rgL+3ZY#pA5DV4?2^8mz430+?WYC89d>7Etev4y<4K+gkY&rs<T7*U7q_kA<|$o"
    "M$=W|9F3SN2029{UKQ9JO)d+swu~s|vhFD#(e&>f6;B6*xSU8gKU7Cndr$l$*Ovkz&P`jIsMHQ*e"
    "iuQV=l+wx3Y~-_n!0+*ii|PdJX~L$TBBDU;;FDcr1fJ60H;NIf`(yIr@H9nKxRD-HJg`HqSkJ(cj"
    "T#RfXvAh&}aKl%7KsNg-|q|&@m&hMKvz~Wj>9!gtj3zit(tJPHz|8x-"
    "qiynR&~3%J#7l8xxX3<+($^o~LOS(b|7)L&xK58@?wujV#vqp9u;WI=~~I1u<bFO3@)-"
    ";mZa5@|u1<Sj_EV?9UeJGSe$-6b00sw_rUgMe0JP7tiHlXTcUgC1Z~hPFpYANEe<$yO-"
    "4Gn+Be|&5**3pgC#f+fyqGJmq>XW*1V0kyGD7%s+cp)4+BuE^|Mr7P)A(byEtD0jQgP)unHoL;WL"
    "ycgebdG5rK9To_N>GaXoN)vs4P8Z2))6qo%Q?YGV7sxR>olTTGbSp@M9=3pCqEDtz0U@bSVz@3Jo"
    "*f+f(O|}CIdqPG)_*#6EYo%;9ABZU8k1SP=HLK0ffZ6V)5wmBbR{suS1O)qa|G115lARF=r*eu_r"
    "**%C5gpaB($_Y3y#*=yllu3(H`Ak`$nUT$P&$_jX@77`Z4Tnqk$(abb3ohkPIENI10LC@+lO4DB*"
    ">;S;l>2BV0!Z3HQ8G6@n#@#RF53CXn0O(B=O4~@88n(s=5*rvxzDHO?g2BrPAo*KEK4NtQOv<UGB"
    "G1X0U+vxbDeULii&P<^yM_&SRbd1s$)RDMlY2s`=x#h>!ctko7gRpcd+y6`Tl%!k;YhP#S3Qg8cU"
    "$Fi4mDLXuL<qQjE|h-=>*%#2COA;=&J(`bWc{@PDl%WJGli-Cot#CV##k~IJdiM!{N@?t!wEbR>2"
    "PT+?vJQ3k915#7jhUWr>4d=)9KZFzE^N@J}=n6QD7sp$?3PS=aHdTq;7WwyIccxgaLvqD(cF3Qil"
    "ohPc00hF1zoE(_(kY{rDf+M17|KFHl7fj+Mx=g)m{vhPW(g9u>)3BJuSM8bmyP%R7##j9vTwtx++"
    "=5Ikb~{?tPw>JgB1|jZ-UVQ&_~VItD9o&TdHhoGIy&pF-N&#Hek7)jA2n$;-&My^+{q>=S-"
    "~l_<E+P|6YtOoL+v?9x9iG%@}EF7QULRJBE_8FTqgmmtm>*e72J2-kn-"
    "8Eh@!kPXa}(+uufh+;*wTLb9sA-?>}UsvzXiYNgmqA4x-"
    "ocbG~XC8CrtTjE7{xLU$SPx3Xu7nRWl?tjaQ>A>PW*T%ze+o|r!)=yBFhgkzKi7W+R1l|DB*EXP~"
    "XT88PpGemx>DhZFUkolFQ*zDeK>Xj*iBL^sp=7)xjF=&Sc?#33N^TAA!2L=tNg;WP6i=j8j~n`o`"
    "p);`@{Adn>=Z+Z<-vy*b~DHeFC!oqWPU_8A2fZ|Vx-G(+$d1~<O^S!`6{`rt9<-"
    "1v2K`1>2Wh&<n(gP-EZ`-H+yP>`W$sY*$Cjffk$dt-"
    "Y8Qlq0d5cAk7mxTG9!}sxq)rY%7`F;tO3`7a3e9-nj%`N_ES;l-"
    "YHLhDOz{0w>5X40y3E@PN!zT6?S9tgqUn^&|?~`zPFGD4Qk4|2@Nn#4gWV5Up_TJ!Ne3A-"
    "c>k^KEPu>EUfClTPc$R^kg@JWb>{X3kU>-"
    "tX3<;M;ZzKpM5#r@mRVzOpi1<JI<sUWt_=nS_}~g|>N|TW*}tufWmf!_nCA?!V}+ax9x%P2GF_-"
    "zyI6<n!lNFyxRF-K-M%mu4^y$8wzv-V*K-"
    "N!#Q$I3)gR351`~pE)_H_GeinE@nt}cZeMPQ?#ObB{9ium7=xC&~gKVgJ<`CHp&(+(=Gk8V(Gd_<"
    "=<!iRsIWQ(R4ruPZ8Iux(a?NHcvV6-3&Q1ZiPg=FyFV%FY|b}l1A@Cjw>!aGpSE-lif>fKe1ltX_"
    "9g%hinIW@|!B7gSSCmjB&TSuwo|p2T{6b5yUwn(&~2mI8O2zKhNLy4CN2Lmh8Psn~ay!?N1U(4Dj"
    "_zTsY;0w($#Z94tX>E1~!MV=Kktp<2&5wv|ZnU;N`^GnOA7EXT{d00()izCb_b{<-=o<f>q1*S-"
    "#vOsSB;Io;tc23l~uUm5cKdk$sDO!u$oaeQ+NaP@V+7l-"
    "3yUS9WPY%1QYQBK>t2>MV8TH2&dFh^9F0H@VozAG;C)i7bh!&FAG#FDYsR(I!g_r43pzf_=K0trX"
    "BSBFS3YELpW5k#~hPc0dAmpD<YDUKJPl{ww7$PL9{^0DHUOGyqib8HEIEv5SeF8?Jf)L!+YX2q+T"
    "|IZ3*7HoZc+EKObp_YXGi_(rn9c;2T>e6$iJN-iQVPDPsN+_0f0@b04M6;DyMa;-"
    "xC>e67<J=%;QsgT<qvyXH9-"
    ";(DdSngguHZKF41D^^woT;>^EcU6`>Z+Q3f7O>ouDL{*Q5?7G^BUHGE3aVIj=@G?{ohAlIAAK063"
    ">Uo-D-mdX2aV$1NJe$>3V{$QDy#&{2V($Wh?wM7&{{2H&~`U(f$ZyDkh!ld`aEbpzMQGjv$?N>nr"
    "8#YoKknCj)DRu7z`zb!QCNPpbdW|uK0^^R%X$ihmT1-"
    "LIvhaXM0h5ZiFr20?TxH)&(NvJ*MTzH!v>z{(o(>i;*J@{Cl^PqAP;2<Jy&K6^986LR{o&!~`kSt"
    ">nqWO=wzEH~Kx%kQDVZOLuF-fY1G`IKff<<2bxGlkWkIa>&E2-"
    "uZ;vFzfy#HJ^yiNPX@Qn)2(zGyMb}SU`JnOzFdUqtrz*UI4S8Fw(eA0l2^$yQiL-&Qxz-"
    "?NLrn+Sc>M41GRxB768i#%*cQhZpKxL0kt~|W35O2m7chr<_faG0^d-"
    "vEk?ZU@vtQlmsi;8>})z+jlK~OlwDoFt+&L|Jrv9p@v{GxQEuvpgNlQX7i`K4KtA%<jQXAHmj^z7"
    "{pWSjilA^|OPb=d&!dvQnuHtqwtufldM{k{SgDngL!8}snPh*{Z<v)d@Cvc^`6Iwmcjr)(YwRT2v"
    "AkN!`mo`AL<c$@O>uq>Gu4Lov|b5$$SraQgo?hlbhW-"
    "w(#IUAKr$NVM;Ul{qPFHh<!%AmkGzn_|5lxb}F>PVA}2E$Evr~x!DkpW2qWx>vvJZw+4YALy*Q3^"
    "5SVnWgkf8@8m{?{fSsshJ#I@p2o#G~{3dvyEbAL)34Qyf#~nI1HfCpE<p{#X^jE@t)}ZJij60rQY"
    "pY5^AhiWgo8^y7Fh`(M@&zcpN@VK8*Pqimb;P1Vs=b9U0hVx`NJ2NdVSBq7tOPHn&TrtznNI{LFo"
    "p0LDq#8HR6IXAZkf36dprlBmnE7ezs3deg{jS2$37RQ9e-7zm|-"
    "nLayLHg$~Ez3P$AW$%)<Cpm?e%&z_x;1@L!8ir_PXqimXSgOvV6ynErE}vo-"
    "u{#ghtXZFi(NYXrI%Iov0!MqQ`iNd$NeEq7Ut;KzZ*MgDe$fS;G}S)@GNdYp&M7$PpNN!2Z7dTB;"
    "`&i*pN0ox~$NT9?TeG9SleUi&~DJJQZBadkle{U3v5WiufKe;T%e<pjv^c#V9`-"
    "cdLT6FEB?7M8mO`s07w)vdgS0hg5{~^-5e(2uc$t3n_{AR5bsGDRu{_w=H3?VpwLbU&BT_X4M-"
    "vTb-V?B+Dg2Lbi-oNkjR>67%#>qS03<n+>TZsS6yQ!`j1Wb!=u$wI>HNPv27;EwLhceb9o9A>wd*"
    "_f1crVE|S>1Uyz4{$@v6If@ax&P!~oN$Ql}9*$$L<GhK~v&dq&EsR6@e<e;t``oA4dM&X>0jA7W("
    "Kc`J;tbGY=shDzam{T0LXchsF<mD#8zTeZcR$5AQ`AZ;1ruPLqGl@6!oddOaTz{RKr<6X{~J2kMZ"
    "aNd)F1iYJ9o~xhFIP%ElUk<B=-"
    "0%EWrTzSmPJe!d&avO2|w@C1so1C)Sv+C`yDtl4Z1@?`%~Ba`R~}&I~Dw5NWLP3>I3e?Jm+Hyii`"
    "2NE<CNz}o|wEj0m_tjk&n79NL+ZR;Z4giZb+PQr}6)O;P2Dx_1Sw8C!l+mO8TWB_$liLq$;mZp!X"
    "9oL8VKmOC!EI_+aenjJ&@DCrtVM$vL<b(dZ9XX=(!FO&Oi4{+g^((#~FW>eLU9!&KRtKt3flEgVG"
    "9uFhTaw|KQz+riQd%re4A7j8WTvsj<ay67tLK1{TCjOFe;M!{Yg-"
    "Rn+)Q5zllOl#>DGGs5^#<Wd=<<?I>g6g;2zcc_3GN)tti8|_lt-LWJ-aIzCsH7-"
    "?PoIh=J)Q104|ZGw{tY9t7MD*Gie0o4*HPEi_hd<MMXFQs~Xo9E}+sCbG=e@qn&aR>k5&dm}*cQ3"
    "|CAQUyR4Yku}A8+PdXp&_XDRnt8IWE*s-A|@zQ7I@O(CD+*Lr#FHbd4jm7whkbsHHAxrLr?y8XK-"
    "wX{-"
    "tQL(u6XT>}S1qrb=FW4>nYDi+X(`y|!*BCrPe}lustHLcWhI#OytQ;LEda?}~R?(m~{Dk&(>f-"
    "s4Y4EuhNq#5&UuMtL(ATUXbS-Xm(Z^dd3blw+2NA8_y+ymw3ih$^sRt8T=;Iu*8+)tD+Hn9+frSc"
    "xVV2Y;>7!2kdNWi6j=y9lq_00FjPfPfGHqQyGxvBYQl0ssI200dcD"
)


def load_table():
    raw = lzma.decompress(base64.b85decode(_TABLE_B85.encode("ascii")))
    assert len(raw) == 1 << L
    assert hashlib.sha256(raw).hexdigest() == TABLE_SHA256
    assert all(0 <= b < W for b in raw)
    return raw


def f(window, table):
    """Evaluate the (9, 10) forward scheme on an 18-letter DNA string over ACGT."""
    assert len(window) == L
    least = min(window)
    mask = 0
    for ch in window:
        mask = (mask << 1) | (1 if ch == least else 0)
    return table[mask]


def check_binary(table):
    """Verify forwardness and exact 3-charge optimality on all 2^19 binary contexts."""
    assert table[1 << (L - 1)] == 0
    assert table[1] == W - 1

    ne = 1 << P
    charges = 0
    for x in range(ne):
        jump = 1 + table[x & MASK] - table[x >> 1]
        assert jump >= 0, f"non-forward binary context {x}"
        if jump > 0:
            charges += 1

    expected_bin_charges = 2 + 3 * ((ne - 2) // P)
    assert charges == expected_bin_charges == 82784

    # Independently check every rotation class of length P = 19
    seen = bytearray(ne)
    seen[0] = seen[ne - 1] = 1
    assert 1 + table[0] - table[0] == 1
    assert 1 + table[MASK] - table[MASK] == 1
    nonconst_classes = 0
    for start in range(1, ne - 1):
        if seen[start]:
            continue
        cur = start
        c_cnt = 0
        j_sum = 0
        for _ in range(P):
            assert not seen[cur]
            seen[cur] = 1
            jump = 1 + table[cur & MASK] - table[cur >> 1]
            assert jump >= 0
            j_sum += jump
            if jump > 0:
                c_cnt += 1
            cur = ((cur << 1) & (ne - 1)) | (cur >> (P - 1))
        assert cur == start
        assert j_sum == P and c_cnt == 3
        nonconst_classes += 1
    assert nonconst_classes == (ne - 2) // P == 27594
    return charges, nonconst_classes


def dna_exact_histogram(table):
    """Exact direct verification over all 4^19 DNA contexts via middle-mask grouping."""
    mid_len = P - 2  # 17
    n_mid = 1 << mid_len
    hist = [0] * (W + 1)
    mid_total = 0

    for m in range(4):
        base = 3 - m
        if base == 0:
            # m == 3: all 17 middle positions must be 3 (B = n_mid - 1), mult = 1
            b_iter = (n_mid - 1,)
        else:
            b_iter = range(1, n_mid)
        pow_table = [base ** r for r in range(mid_len + 1)]
        for B in b_iter:
            mult = pow_table[mid_len - B.bit_count()]
            mid_total += mult
            # Precompute prefix masks u for a in 0..3 and suffix masks v for b in 0..3
            # a < m -> only pos 0 is least (1 << 17)
            # a == m -> pos 0 plus B ((1 << 17) | B)
            # a > m -> B
            u_lt = table[1 << (L - 1)]
            u_eq = table[(1 << (L - 1)) | B]
            u_gt = table[B]
            # b < m -> only last pos is least (1)
            # b == m -> (B << 1) | 1
            # b > m -> B << 1
            v_lt = table[1]
            v_eq = table[(B << 1) | 1]
            v_gt = table[B << 1]

            # Endpoint multiplicities: m letters < m, 1 letter == m, (3 - m) letters > m
            u_cases = ((u_lt, m), (u_eq, 1), (u_gt, 3 - m))
            v_cases = ((v_lt, m), (v_eq, 1), (v_gt, 3 - m))
            for u_val, uc in u_cases:
                if not uc:
                    continue
                for v_val, vc in v_cases:
                    if not vc:
                        continue
                    jump = 1 + v_val - u_val
                    assert 0 <= jump <= W
                    hist[jump] += mult * uc * vc

    assert mid_total == 4**mid_len
    total_ctx = sum(hist)
    assert total_ctx == 4**P == 274877906944
    assert sum(j * c for j, c in enumerate(hist)) == 4**P
    return hist


def self_test_grouping():
    """Verify middle-mask grouping against brute-force enumeration of all 4^7 DNA 7-mers."""
    p_t, w_t = 7, 3
    l_t = p_t - 1
    # Deterministic toy binary table for l_t = 6, w_t = 3 (rightmost-1 capped at 2)
    toy = [0] * (1 << l_t)
    for mask in range(1, 1 << l_t):
        # leftmost 1 position capped to w_t - 1
        pos = l_t - mask.bit_length()
        toy[mask] = min(pos, w_t - 1)
    # Brute force over all 4^7 strings
    bf = [0] * (w_t + 1)
    for code in range(4**p_t):
        s = [(code >> (2 * (p_t - 1 - i))) & 3 for i in range(p_t)]
        u_s, v_s = s[:-1], s[1:]
        mu, mv = min(u_s), min(v_s)
        um = sum((1 << (l_t - 1 - i)) for i, c in enumerate(u_s) if c == mu)
        vm = sum((1 << (l_t - 1 - i)) for i, c in enumerate(v_s) if c == mv)
        j = 1 + toy[vm] - toy[um]
        if j >= 0:
            bf[j] += 1
    # Grouped histogram
    gr = [0] * (w_t + 1)
    mid_len = p_t - 2
    for m in range(4):
        base = 3 - m
        b_iter = ((1 << mid_len) - 1,) if base == 0 else range(1, 1 << mid_len)
        for B in b_iter:
            mult = base ** (mid_len - B.bit_count())
            u_cases = ((toy[1 << (l_t - 1)], m), (toy[(1 << (l_t - 1)) | B], 1), (toy[B], 3 - m))
            v_cases = ((toy[1], m), (toy[(B << 1) | 1], 1), (toy[B << 1], 3 - m))
            for uv, uc in u_cases:
                if not uc:
                    continue
                for vv, vc in v_cases:
                    if not vc:
                        continue
                    j = 1 + vv - uv
                    if j >= 0:
                        gr[j] += mult * uc * vc
    assert bf == gr


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks (do not run with -O)")
    self_test_grouping()
    table = load_table()
    # Sanity check direct string evaluator f() on boundary windows
    assert f("A" + "C" * 17, table) == 0
    assert f("C" * 17 + "A", table) == W - 1

    bin_charges, nonconst = check_binary(table)
    hist = dna_exact_histogram(table)
    charged = sum(hist[1:])
    expected_dna_charges = 4 + 3 * ((4**P - 4) // P)
    assert charged == expected_dna_charges == 43401774784

    density = Fraction(charged, 4**P)
    assert density == Fraction(678152731, 4294967296)
    print(f"w={W} k={K} p={P} table_sha256={TABLE_SHA256}")
    print(f"binary_charges={bin_charges} nonconst_classes={nonconst}")
    print(f"dna_contexts={4**P} dna_charged={charged} density={density}")
    print("jump_histogram", hist)
    d_str = f"{density.numerator}/{density.denominator}"
    print(json.dumps({"interval": [d_str, d_str]}))


if __name__ == "__main__":
    main()
