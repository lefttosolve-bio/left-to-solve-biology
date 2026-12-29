"""Standalone exact-arithmetic double-bound certifier for the axial time constant
of rate-one exponential first-passage percolation on Z^2 (Eden / Richardson model).

Verifies BOTH endpoints using zero-assumption exact arbitrary-precision Python integer
arithmetic, accelerated by sound Higham IEEE-754 interval screening (safety factor
1e-11, >200x above worst-case IEEE-754 rounding error) so that every non-pruned
contact is evaluated literally in exact Python `int` arithmetic:

  1. Lower bound: mu(e_1) >= 1863520664353252602576328142718996111826150 /
                             4653660349536068961170561156021785991104881
                          >  0.400441915478
     (Jointly optimized transition kernel P and site correction K, oriented symplectic
     bond-flux gauge A + B, generalized aux-aux and two-P rim commutators, exact cone
     and attachment inequalities, all 113 infinite-width blocks across Near/Far/High
     regimes, and exact rational readout.)

  2. Upper bound: mu(e_1) <= 100000000000000000 / 244506386786418781
                          <  0.408987271516
     (Jointly optimized Lean-legal 60-parameter transition kernel P and all 11 site
     kernels K_u satisfying all 27,225 cone inequalities and walk boundary conditions,
     mask-bit oriented symplectic bond flux M0 + ML + MR, generalized rim commutators
     rim_raw + rim_PP, 828 exact catalogue laws, and all 2,486 pair blocks across
     Near/Far/High/Blank regimes.)

No network access, no external files, no multiprocessing; runs in Python 3.12 + NumPy.
Prints progress to stderr and emits the exact rational interval JSON on stdout.
"""
import base64
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import gc
import itertools as it
import json
import math
import os
import sys
import time
import zlib

# Prevent OpenBLAS/OMP from spawning 32+ threads inside a --cpus 1 container.
for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_env, "1")

import numpy as np

LOWER_PAYLOAD_B85 = "c-pMp+m0?vawO(=>FX>Yj}e)?<B-i60>n@tIgm6Bq90^lUiMkkZVYsxE3wJu-fLC;hsX#IcXKoI|MjPT{PX|uAOG!7e|Kzu`uBhSk3awE@BZ>Lwx4_ZIk%r<+qYvow`;q%XB*qx-tF6t{Xe%q{ojB6=l}kXfBwJx_`Chg%`ZLuz3cz;SGVKXj&nP%yvG0h|KT<M{U84RU;h5z@)Fng?eBBm$8lcIeZAK)&MQCkUh})J@44S+ocWRC`1X5yk2&+h-}#Me->+kT&UfF=IiC5w<NoqP?|$y%y2kc=V}Irt`M3SL&-*#fe1v^|-!boT=ck_M+s~Od8{^9l=G~v?+TS-nxt;sGp7|c<`+UcKp8LBU&-tDCnQPqR$&23kHusgc^HHAfe)GNl;otuC-~T;dYu}zRzvG?ncg`%)aX<5Xp8fvjm2WYQXXXX&dye^B+j)H7ystUV^UYVg?>B#Re)*MSzVmqU@opdBe2*(j@O*DR=Co$}c8%{l-*4{s@y&01&yf!{zw6Ea=8Jz>fb+idGx<vA{+;8<lAeC)J4W8<Co4P0z2{5ix1PPPHnyzSeDeyQFMN;lINm#N))n`m&MenF=QZ+8pS)yNW<2}Y@9X;Vsq!NE$NN05`yIzMJkos}KKTCL-<t=s=dJho?sH_t^ANKndCNNsu-U19|3B=oeC=yK$D8l<-sj8<PCM+o^7!^6@03UX^zm)SJ>U0y?>Xo7z4!I_z{hjUe2gcb;ri|`pWxi=j_j$d_B?OjC!6@o-;R-A%*u>+vlv-`d+zygd6g@_n1`G{eY#-w)SFGzPx|lw?VtbYKk`|RnWyk(tKNA;`;)i6JpS#;GM@MOT{iVQcR!bh`R>P^UHF{)aoyQbU90THHy<j0_uY9sPku4$lVf$}$zNB#?*5+Hb6Gd*koU`LeOG=wPbHuJe6~E@BTp#1?ah9;&Y9i(lLg4u&R^tFWS8YtHXD9s@$xnIY`gjOyCjzU^&kHA-~R2-|L`CG{ICB#-|8<vcNY7}W81TC*>hvhUdy5PEZ#gA&-s0QyBvr-*E<XU97k3wzclT}?5Av+e8YU${9*P~AAY{)mlw^c>Tb>_?Fm2nUGiUVHcB>3UObyTFZpGQTvqVQ*M0J(vK!AQU;1|PFMBKdXUj_a-JIV1O%CrkvNy8Xvm9?0cV@lMd>E^eCpGeNPd@x<vwP7e5#q}3&F|#{?%%Nfb7X0=TdyMvc6v;C!|Te%&tXa&@*d~D{%6aZW^J<~&+F4?w@jO0o>{Q$+~dkWWJT|LyUv7-tjd#ZC|dLnf8Ok%yl5Wk$j8rtumyket@2Pk@H{-b<8-F;mq%9VNt{e%coWm|huJMpmN0Lf*L$*GvWpJ4!=8<sXMG7VIT%?byC8cb-zLW)aqyaVPR(P(?^)U$ntVn-_mkzD`CM1FXV&aK`&{yKpQDwJny+$Z@effWyIw5L|0E87d!B5L*Y5Rii=Iz(=Go<&XP-P*BUYZ@A>1dT<h*9vc84UI%`VXU9cRKrj`^8qXqodE5>RsT6Eoi}!Qu3d*>DMA`5Hp_oNs>d%n`cItn<C+&4!oFE`41h*=pirK48}DNVLpG8hM;gg4dg$*|$7FA@%c-^Z9&$C;yXAldbD>?bAB^<Q=nzbMCXU3Cz1wn8^2>`80X9Pa<gccJ7va%y|k3<J%rjY$oD5>iLxU?Yz{L)y>*x5pp)i?;?tvdHy-@$DU}Io1^!hN1I)fXqFIvUGMrRBXKPsB9A1yBhfz(?{s?ewl1N3s_yiBrq3tHqIrPA;U-pQL-{t>m3Mo(UavpiuLRZH)%)(&INuzMeB!)+qDkU+Hb?$8FPANJ?unER=#v%7ZppE{Md-s#-mRNBmZLPghkvr8p2Hc=O_v9lm@(Jmci?g~_k8J@lX`V2@?^x*+_yeW;zjnpBc5Nn5>2x`avyX>b}y3kv-;U6*=M=H^W<M=G>1N)DpCIs+g6ax);s!evab_o5<#<ew@WZ5>T${4vw`Qj8^p48^RV)R2|{^9dtNiko~>;M=DnXpq6DX;F#hItV|MNG#qv)H2|0S%Z29ujGtU0AMG}#(gt)ADmLvDXllwAfEU%h-Gq*=xZc8-E$2krO#E~6-ICCEUog<(4dwSdr%(=8LCv7J6NV;;lFszq-kY|`6)$1g$nPV#7NhT!Ax|{)VXZIpmjl60Os2ep8{L7*VB%c6$I8`J6@H*$Nh3=ti-SKu?K514e*+(+0qx-o}+Og^Z_#?^*?^(2IQ(3gfW!&T`Ynh;*{cy+&vrKsk2_m`NbHMW;lUg~&;z|BBpX?FLKG#;h>X$vALzqL>>pi>Iv(KYX<U5ZXt6{I?D`eZ`2J^W0+;pBm;`-C;{}MBN(4M}mmJBPgU^=hTg?`(SbZ3`NO(8x<J16<>8$P|#5@z@OXfmwJM$Rss63X0GSMQa4lDv0z`y+6FTSDO7%qm|ru_{+sK2jdeOzg{bF0dyRkiPYj-$j8T4V#WvUNOJxDs&E=ge<p=CviGkCYvd7A|F4O`gY5)viwPqb5!!G?y^6Y?)lr&<<Pkc^GbP>w|h@+`eSqDC1sm=mVX3QS=&fB5f-gYVnhPNkQwC!WmP?AzkUj02?EpRyCm4VZ2k92J?*z_izEy=c5cC*qkPe9?mUJePs;VMHvmf0vuK~|TGC<%C3>FrT<*Rp2}x8`T;w^W-f;fhX4w>Zd|8lQe_7z1_FYPlL?-EBK5g#yvv*T6wxqHNV7WG&ZRzHgU6=irOEya+AGb#zJA1sc=_BVbX{r)u<~(HI4u|sn+b6mI_#{{Bn{3QiGBTutXR4|M9;s`RhLiv)c=nVWf5~4bO6CQmHThI-x9yWE<uwz34k_srXP=pel4?fIl`Kf!lGMhkN-Lgqg}U{UDCD7MC6eyR(Gt&8Z~0#N=*a<P>Pe21dMNs`&aQj`DUmjJWWG^e-XX}9dCjD|dAK<~NzHOu<sM1w9zxOGO0Qo>xXlHc57#)>v@ZK0Z<$YPGj0N69#ziKBUS%;Ipup>s>^51N@Z`kJQGqJsH{(R?zv^_r7XxA<jdxZWxI<0&AMK<<0pvU?*Dv?<YB8O5ZKfON&WJ8QUDI=O%6$pT{clGoo7AuR2tKIe<E#u;hrrZbFRb!CFIxQ&qaL6RC5PPOj{3nudIi1FAJFik^k)S$*+6sk-{hQ%Vpl|Fxz(*LfolI@S3vbnLMsO*+F)|CFJDZ%%*V^WKe3AETe=+O_68+x>+~XX8tLA{Ww-`ln<W>^!T&KS!-C!qwKd#8I#?dtJb+lMIzUGB}O)b1VBwJ9H!Js)Ia6EU(>eyL9W_Yp6U+Ht<}6f&-b$Sc@$ZL?9!~O_sjoFWKgf<5=*c+{i*9Kk0Bf6c8XL)dBYr1Cn_tfu+McM)jee$`Nu1dLXNPuYEDAJq3`9wQ!-wUqH0&X<iEObLot(6nD@z{y0XEY{A{6op#;MzLRfS~ZQ|IW{&-sg^a{x*NeXhd7*4+4RdwF-W!z`U$Fob+DL*-3mS0FJPH`WrCeEtMCFMr>m$N17r?koc=J?oot;KV)b0>U?()(;-oZB>OaLB~ne82CWedIei=gDr4JfdClpF1{R?^OJ$4zdlhUFA7o5%<OigK2gt97~mzrxNu?u+8qy(NEqeeEZW+&GbCo*JBi%$j|LElLP}`&Z$Uq`{(IMFJ23mdsw;Fa@PHj)wtXYz#E%iEJ?(f4s8OOVnQvGv)MW$pCZBQ>vsB)7kVzYjrQ3HkJ~nD;gKfB<nt62$Q>!VCzfR`vWN19`Dl4ad36xTy)xwdsc-_B%F)RUo(;C$?({sn+|ScrjfMufZ7zi@6^thv;E;_weN*8-e1jy_d2)NRsyuIZ#H-fdm0ywsb&VV+F+>&$2uR$`NzLCYIP>l9UIRl;=pM8!Aq~<uk18cdwrciN7CE0f8!r1jyC)m$=@b0P{!kS7c&j|fH7W{bvw2pITweQgL_Ml}+o^Q0qqF&*mSS6?0I(@nlxoJO&W=txm+zPzot*NOyY(dI<!zZ3w@KZuCa*A&ER%9EYa`KAa^#JLY2`*so*dEySut>mAwRMjLH_NsUvA!fmV9yeSsw2#dG~f8#H^<4c*1$|T%3!RdFS4QD1mk~b)T(DPcU09q)#c}3*CjM5?B&#vz<o|ke8J(TGvDQlDBs$78&{k?mXaA(wKvuJ(4e?T+fp}+zBbU4vY9n7xJ=q?{%<eHkX<_Z=EXpa$Da`@$cqI^D6pz3eJj7OP=VVc(QCs%wTI-qp4m2C%H`Fe90&BI`Tk2n9C_y0@wyR<KZOsxS8^k*>5uB{JpY1wG7}dzv}bYuz3)<fwLFxJotO%cZuf(LKPYt{5BQT)$H%~g!>Npc1mkc!X>#kdHzxH%320I>bag?9M<D?2P6ee-sblcxswM;$KKZR`7x=J`~Fk$<YW1&S=wBO@XdT$+4}{?Xuah$Cz;Of>xDOLkX-$#ZN2Z2+dBc!yCieYwbH9!dj0sBgfSuY>YBW+^X!)t%p&RLZb`|P?<>byRp^hT!i|!E<8`vm+1zJQn&b-q34$-EmbjPbcPNxR{7q7Ef`x~e>`vaqky}Bf#s;t^l;_DSC$oi$H9Xy>x%u;!dCGZ_0i3ZKqIMQ2>-*R=E;1FtP;z9$f}`cd(w&@?ywd}o%mRX%y59vyFlY9pD-8B`DdHfhcY(d^iagYuj8A4RGxZsLudLcxJRNQ@EmeLX|Kbp(WauL2#q-SbTW`}cIbOo`;S9}g>0O2k@KKWISsevK1&h?!IWE4c%;&H)P;AjLZ<UX_pZzS^>r<|jC2;dL2{@#t&@@+<+VxFQ3rYS8!tGDXw(V+qmHa0sFl%#PTY}91Eh?__%U1z|+-EY8%VjG><zwVF*mLx=hBDVpR&nN5N|uqek_jXR-(ZTo%I&1QSH7eY?E*g~-l^ah{vl3gAD&+F*s^d5av-yrnD(`D5{$Bcb9j}9vg$2sDZb^h>%)@;ZE}J3R(b?gtupt~dMKHyGk4^V)SQ>5K`zpK5VudxQ!<iU6``N7!{F3F;P4bFdGow{zOKLx*2$Mn%u#|QGi)LFs#tQCyIGPE=VnRhlzPj{bNzkt^={WKyCEgS;lj;lokjbzM)I0Zvn3bsx-WhJwE7TPT46u0?9MyEcG-LRl^bL!lRn&9$qJ;Y*?@U;Ica%;_xq!|5Hs>oT&|iuiQNtP=c58mr6t=+7Vpu+O+H<V?4qr>O1^B8hAipbzj7>wIuYPB-EPgphYRWLDSry@J)khKQKD3iP@7+{<V*WSlK~{4nUe2(H5rp0CW<D}-X&5^%(S*PsMnM)LymI`ytA43s{xh^_Z$xCkRfI3oRHxh++@rNiP@QXoVUH1{6KR?aIor^b$VcGw|g#C&8FQoT%h^?huS6y?~spOIW#%z3iqbzA4Csc@w&P%7e(&>7e=aC;|u1IWOF9~Svk0Ls^!_lN=D?Ou^&g<EXmqryGi$x8n#<=HWj?xUVEW73E2(^$N{j;4{POBa(w{*rH#GDJfhw(+2+X_lP)Q5^8KdcmgUP<|I}33Z#R_pp1{6uZ!v$kL~|yR`{Wwhq_yhwtXOtWvY<UD*%7&CE2Zq}tfiHbntcE=I7XxP=b=7;s~l8tfC&8-c?BF^E!*LLq6FyV04=WrRsce0@`4}gekOo^mN5SgR31&Da>e956-1woLo&h_w3hRxEb_@5ay=n6Np_J_U;_i&`=vdZTk80%@OI|soMA;^dlar}DNweQyjYr)hjW4qR8D#Bc|;D{BVWnWNd|Qv+MIK=l_0dXcu4@<vm0N4(ydjIyQfXuB;Bds5;fHPr~E{w`~o_)eD=0>-2ewnGG9TtKV%EAvb>M`)0G8>Xn*8rU*phwRs9I;Run2d-D09b4pZ?&-L~v``G$U=ZFOlV^zz6)1x$V0)W-%k>ZWGD2~W)^4=}Zy@s<!As~5d@`{`sKGKT!B4e#t(^v8jGrC!qBoZQ?GQc?Gu%5^BCAYHPRp;k(G1*knwa)t*uarT%i8a;(6be`bOTo2g?DlL^@!tySYOaf6DB&(kU;{sm2J!nF0E<Xo1U*NYvmQAULnfyu0kuCW(lxiv_HJflu&7Jm<cKK&p3!t&<mAth2(e!MbaP%~hS`vd|AC>#)`{fgR7VSMjiWA|lcA(tf#pV;n9`XMKdHXb%PVi5jfG@3$AX?^nEKflEeu2G@ocT~SIM!O44xAdpHU6lay}E13&+9iPwbfVl{oN`(|GDz=ai9q;lnSqZt}4ycyhfg*D&w-5w4ZEk7th%SllF}Cd9=g$g8`7uzRQXpsr2X19y@t8rzL4wmv57$CLF4eo!Wv?_SW>e$sJBHJ9XHli;>04GUg1lV-6`9vYTwk;sNa!TpIkc7Da~(M`ToXB_L>ECq615ReVyUw>^e;OGJM(;4}+#df?crbVwYvJo%FXS7X!YhN0*ADnhfEw=DH3j0J4EJ;xSk2c${W@af%u;LjFgFCaP}CzlH3I;WtZ@hnuHUu~id*hU0t>LE@hn$OV-HAme;DS&fpH0F`)4py?5T-<7|_8Zzhk>kuZBb~IaNjAybbDc-0e)vGH!*aJ4$p?I3eNXG`uer%ywu^R@E@h6A3p-_Yp&Fe_?E{%Cs5%iSIam8aDZP;hpyLU@n|exH{p<fFyywc&8BYk$&T4@#2gz$n3L%}hXs^BG*{%BK#q3CFG1Q?)t`QibgvAXC1BS(7dK6X2t*DWc-SD<EqV+8?&V8B~nrNUfk=y3D2#>k*5*vDTjajmXLzG~E)Zq3z6p~|8J56t=s#Cw}Qe3S=ZJ`uq{z2m0I0079m3vvkJgvP%5IDfReHFpEtJ-!@!`I!Ne%TVYE5;^u;mxzl`8NDt?eH{Vmh<%Tc>MGu<hZDGmhP{hxkPug?veH=ImK?}pzrjREz}bFYI$+Hz(1u_&bkjF1SF4v<vwbsJ$XuUwc{)7kfaPlz-~(6aH*3IaPZ<4T{iGBbXm?K?YK0hgy=q5Yzf%ac7WUdXgw?#qyS3BoSOo?w_Bus?WYVIH85&YvuMa`{;j~9Eqg=k?8W@1W2_M>!N{wrlC)QH3&I8x<#U6oec*>V39mgnB`7EyXSo8K>{Vk_BC^BF9}J&UlH=^V)MuYeR-_QEfQiuH9soaYg$YieM%yCo!p{lCR4^eeDL>si5(5=rPK?svh4kkolMJ`5rLdk*SFOC9z|<8vK)Y)&3D&bWFVj;@sy1AxS^2!0$B+v?k1CtL9jNkHN+8MpcaU!tp`KW7PHQyP8<*9TdgjP%fJd-oHn(P`dZ4|S7sjhhehcMaQkk4Jtb+VaS!QbQqhvP~jk3{YH(FTc^6%m#P~|1h<NJl&QqU<WoNLIyqiG0<cYPkE&*`4uAF5am#caPXvCA>rARSqfoc`}CZB0s+7%tSO-~gz|n)<jNNwjUyAd~R4X(8QjlZ4OB>{_%YCw_}uNFMmx4c$^mK41nVZT7Lt84~<7JqK?}%r(?p>W9rdBx$dLQ718f?cMS*T}7kVe{!iy$41=EYv>|vN69m=G@L5E<Wxm2i$uRXSDC$71@K9(?BcO~8nz1VzB1taN_OVg^yj$CCd^yx%|?KaFOtKLa#GTYfrE|c63C^3qyxu&rHx>X94T1Ags$gUB<=foJYz^pe$p;47-fMya)g&hhZ@YU`UDe8781F(6iZ-ltcoE*cXJ|_3?U6<D_wgeAEkffCeNm6dr4OgaHpwu165E3ucy2Y<@WcB^#PB7{unJ^uQq)mEx$G(_p<=}Xs^SC3@0rK<R}7nwJb<r%ooTb(<rlVvr*6QKexY3sE1f{OKm=Pdv1iQ$i}NBJ&zu@Y{%JTS}ygqvkSxpZeZ%%%`5!dq4sn?zJ3gvfUBdiBQ;CjEAe}~+Iv%-Jlb*%6yTSeP|4~zKV7t2$H0A+H9oH9TaWbs*ys2rD4$>JujE~C>t9usnlleQ-?UW2&xt*X9X*I}U)dJfaKm-?6(9Nvt>i8oZpI`=`AO)qkm5$qj(hy|i`WDO>xtjRLS;4>Bj2xOxPai7HPNzKZ`mB52&Wm7GnOx!$M_-Do{-pbwea{HFp1SEOly&xh(%aq&9(EO)X4B*c=j#15DjueJyLj}%;PLxI`;rG5%`4;C|`Do%e^aWFBgisTJH&~N=bxyyO#jy8)f6Rp6aH;Tg5<qyj^oxy|&y)vKC)j@~JQeG}<#wOI<qoZ)LRV$8kkOL6<o078r?0_gUHve6_@vB)g9^Qts;h-?9O~A2>th4}V(;glaHc0LYlF^Qft_DV}1$qVQZesfLr!EqV-9n_e^==-pHiS)O?`U6I3QUBK(9m9sbQQY<97dRZ>6Q$~obaKl4REsd<BUgv$~Q+zHS#LlvH?fyogqIkRAwnK^JL&c9l6IrDDbKp-LA;`Ngd9(-rit+jHtr=kU9Qf1{Ur8n;WGa!|#2R%u?@o|~mM&$b_1Q%;1@zICO$L5rWuZ2_PO0|vt4j$-(A2k_pqVzvUaU|xA*yJxEmbMv(9E|J;xyKB!<9!Xsw>>u(l~$HYVC%%caY-ZY@-(Vr67ZcfC!Er1?1!%q_}!~QYm*}-qi6e{AgS6ZdeSVB+7e{r4swF)moppT!wnng=tNoS+hyGeskGR2;EON|E?94L!Czlc63R)E7X<Qwpc8_W>z522l*70bpld9<%gq)Qj+*zgf$TWfn0%t8-)9NIA{_n`}6AUf#9Jdl|OqYTtO7l3zg_4#z-oBr$VK=<MSS6=Il*<$|Sl9%6$bx2muP#d_7!nvQ2F~Tu@UUoKKsyC#!NHG>E5Ix=+^_*qf7$%<6XAFhX34!dgKB(8#$EGL;E3!fe|mm79*}QGi$53jJBWwA#e4c#sPh9<!ID_qH{Z@cL-Lq6up)e`1{L=PLDPy0UMWmO@<TAsas503$OcRW8+LU=L`ZB%8!HocD7v6{g>R6;qIMefj|=8}tQ;60gUJM%s(IP1xNrJOD56Te(3$g5FFH2FPs3RrQq;^6vsI3XoBnlsE`Gb2p%iz2}w<c2f_?!1lM#5$>y@?LRsN(vVL$$XX?^&<5PkrdjqjHAo~^eaLAfS`!8+D{L{M>3%riIf{syJ*zu1@8`SaE@`aIzOjoi4ockUX3}Ftdu+B|Y_(DVP)&YFMblCsTS3aM6Rsk-fGj#yUoTIsANPqC+UzBUdbNtxJWzXDFTa_UEBVl0eHtNl@VM->e2lUonrX`}p4N1?r*@vr5=22Qi5nv}SBsB!g1`XwZfk_(gb)1{q&zwKVIL(95WbMIlo{%C?LyE~I;_A$i81sE6*2GPy{ew{(mc^p+y-)qisk8@*yfQe&O&a)Ar%*tQ%-sCpyFdJ3o0p0+DDlZ#$Ka%4uFf?G&$-w5{q6XGHJFLboRd6p+oqRidKZ;_&2`gmCpj5QxIw-0k5E)SdrP22|)5FgkW!U+^sTa5tLmA6M~EhY$Mpivw7m@^0tV%b<WX_!{Y>FJ;7Er9(%x42Iu0K9xh5f`nHOu6FvRh*{U<oy%bKIXvwu)QarloVUmQpCbRLWhE5=NJ_(xHu4=RI-nO0`$83`+YK)@O6I7DJiwZs~tH@_jNr67`K0Y*AvIphdp@_ChN{?4_E)No)Bl%Zy+)r<dekB`Z0ypF>Wltq7MzO^l-G(IFNA)XXZwI!wF;>%qlwdDgSFw06_W;ECDyH&_CEhx&dL)QKj$rbJ3!CeNPCX5ufK%M?;a*FEjE|#xFGJQ^-3!!BZOX%*Re?(hbCgs{3F{uXXYwGsEh0<`)FMa&b%La+L?n>uO_W6h^zDF;;yeC1dlV{rYvk#J;2!zKtbxn~)k{vZ%Oa?)PT{%miGzn)<!&Wa@Nvl}oK}FwD<PFv?G+CA<~cVq)_fulq8K$^FPs@1`Kkq!dfU-7`>C|6QNdHjbji}Z#7L-KgBWKlIY**1Qqu61x>_$?!@igr2?zO}3BdqaWZ0wV)<f!~pXL^O@iRa9U_M@ZA&Gypgkb%Vn|Mc$1zv)EuN$#nt5=}Y@D>KlW4Mogj7Q1b?tg#!R5s=#W*KI?24~au_RVD>sdiFDjy~JBN&r~NkOe5q7CwCF1l_HAP-5kS*&(9=cV8q3Fm<&!sN=~$#gbOy6LdL_($bM-bKoJ;ql7TQ?!|0%rRt581^7ytnri5aVh+gMVdU8~=!w^A9HWyf#7nD8v~2I_wzDyKl=n&bD5c!D1Oc)}$M`HTB|2!|Njloe)(#<rI@-okUW4t?x!tum`&$pF)L%9@@bGeBV8qen<)A}kK1!I;3+HubX{RQcQNtiRPmIM@Qtw?HArGM~$&zD4T#(<pbQlP1z9(g!)JzrD>spLC5kQ_2u#>tM7yHl<K`DTvuNdp`*xwH73BJ@E+%$n87Hv3np&DMlB<0$4dbc`QcUvMlok--eaTP?4@AgQ~@b~5SxjA#=jr^fTFJMN>{}ua%I9AjEYynwG^9lpYzifI5vCBt8MF|dB-gQnOE^^RqSUHU<y=A~-j!6>m7Cz`6pJ;hPRL>1vqBsFg$Xp_etXQs_Jh^PQ941@%DKYq>kFvL2T?&U=Cj_jtD<ToYH|wevd)uTTwfxq(CklA=ZNPYn)fclGjr^=^;jWMswON)%`nba_<d>zf>$vRw`0#{%WtO{O0~#rWa<-LR(VROMN`?F&oP!zE%fPXVn6<)5wY=a6X>-6E9R{#f;e6_V$ZqfLSY2yz9V+#<@@wgXH6T4y_6q`IyXaH<4QVB^Nkpq;r)PzYXh*anWhx6z$h*$+>fzxHU3<Zyrzuf`eevR3_aEIW7s#!^|9TdbL1Xl@!0gba(Atjn+CMS4y1PVZeV}9@6`i3Yl@q_?NM0A+DkN6Ns_e4fxw2e$DH?W36v(9s1sD+C8WpOYOCTd2bdH^JQf_Ng19gO!!p?f6_(4+QSu&^#0|uV7BKv&egZ)o@Fw8m-WKZ~w$O5}BT1v489iCN}(3NTBp12FC7d^=jh>wWppq*kQW)8LCx)-HsFd}{D8{s)231}*lRiIeu2k%kSZ?3Ml{w`*-cwc;I>vlz)wX3k{&bF2*)0$LZDedJzYhvVzkPJB|*&AEFT=HKHQ^#mh-+?<PLQziZ*GRkDH&yS<UPhQOb_!%H=MK9z#o$N3akf6vp+h5nuXWFDda_@Ff5k@GQ?vDE7F%ZoXqdFzR~dJ65!>Be0cF*DdX)iR69UgPe<abhFb-V4MSJ_+?Lh1GTl8|5l<sbf25jynsltP+kbIHD^rY_cZa1mwqlDbabt(wMJi?f^uu_gBq2F)$NTemkZ)dSy@WEa>Z4qR6x)WODJt2OUst%DzJkF*Y+hT!I0qm9PzP&R<+N!GdUaALyjSlgWileG)V!$l*&##ib_X7hC4AX#zXt30r?GoV7+b>C=iJCR7;n?SIn@OyPOW+3R%N7@gZt2zHpU9^RfWPJI59CY?J|ry(H+?X!76JB!Iz@(rUm$J5S!t2hb{DPgND@?9mW=&<tE$OLZi6rxsQ<NL^R`L>%fe*zUOp|UlEyGY%GAJ_gcDZVK#-!mnUzOEs=;xIED!`R0obhdNjZ3GPAYQJW-La8TTC??^n6yRIw%`fi;yr@Jjcl`#kXCR(t%sS(l5VfSs@64Mc}E?4)z9lm!7JYS`M%37MT!={Nmcc^_<D4<R~XtL+&I$)PnS@ZU5$CS79e{&V~KG-8kjSJdKj)Y}Km__azlAIe2CIqmpE)=^n2Qt<IfU{BdtZdA77gO#CQRE8YFcvnURJl`s7s?MjLWCmjLw#}`+CjUtQ<#NduL;Px_m^r@uQdj+}|X!1o6JIhGc<xlpTRlnQB8RCMD^SWE5E&HN}9U3;hJ`fVig%VM(?s(GX<hHAdo{B`GnOVMXlLacZSwiu?GO@cvA8Gah!}L>mu3A<276kGo1>F@Tfnc=6QB@Mwq~2O-ZewCoC-QBt;9A;k<-11h+s5B4wLGys%dx4&3;ZIq7W8vMFy4f?qkZf-N+=|0D;Dq-`2C8TWy|Nc0Rv9yyLv*<Ak-s)9A{%xu!+8Omb@wjF2sKkAUL03lcRjgRxg<HQ!l+V9U5s48UE`zD&6hM`V64>M82n}tX2@Xx1}@UNVA6HSybe+w8CRHifW_pI(c-2bnIBA5;f<<Q$;&g*uOAQe5lb9H)mG~ND+KA|JjgKd)&xGc3JCL?W4q9W>mIXo>y5gRcMu4ll(z|8o&~CFqjcVBQ6w$8=63C$763)Y~acHUKyoZO*y6!+U>57Ei5{`;MU6Ci0=yKCLC%;DJIalimZJgr7Ztz|E%WmLe!ti5SLOq5Ap`sKl~dc>p!Fvz)sdF7OHLmY5}Y#7b={^?F=N4ljgO_66x5m2t8;t9zBKJDmZMeX3FoYDB`CqYG^CY`7I@0qS)JWQaXp)SzQ9GN~SyzFLZ^$!qU}kHX%qJN+dPukcz1k7htcz*Ww@ztq|G6sIE3q_i9_1irGhcS%I`f)Z3<U#er6mF6kl?58^Che>R*RIT?xW<)X!IcX8H(xU*<n3Z|#LDJ1y^fR+p)6$qiF3T5zhah-0$l~b(;`chFYhBH)>2MopqCbS3q;0Aaol>#no5V1j==MeE&v8(8`7H^}ho(vm}SA$`)+-MSgmR(CWclkH5^3e~xN!W1<oJ~8h%+l3wz<VmHQr@SefU`zTX|mpK5ZxpVDIc@HipX^==40v4I-(*wN@tG!P1$_^@?Pw#L@ez9SRidiUaHCt*BPLGZ&Oqui9-H0&$)`upfnIKYlH|pN7=$Pq7a;}5+LyZzKyC|PJ{=Bi1M7rx+FhN5hM*fVlG>$?~qgxx!@#K=mFw1kSEuM^z7%B2wdO<NyOemS+qeB^}g-NqG}O39o3;yW9PI=%}Znkt0NGhVYbMaMb>hAp`k6i9$jpWcGsm7{?gk?R?w`V)5u`^(H65lQ}z$7H~rjRhP6V0%y(2YK?5e%-PL6K5%kB2Jn#eI)mH=<l&@bww}eV3a$F^~%Hjb`u+RJ!`F0tY@;?zvTI$wuW4`(&CE8>sTy1&QwuuDqB!hk_Em4k@wT~U-G2C!g-)Xc<4Ii2W4EPABsXMWXSax)Q@FPwFu1Tjiu{i57p}hMl*e*u2lLa6toH~)uY$Iqxtv@Q2N3!$VCxecUETu^|l32|eDxwBh-`JeC`Bei1UvAf~%GMKNN-7m1&`Wb`x`nT{I`U}gw!sCP?C6HAB(Ey7pVksW_10;s@~=Drl9WoQ^e|80dA`S4K{s%RnvM>aN{DJ1EedOC{BputAJ%i{<0$dD9bL8gGyTj_eaWs&K-&lTm!7e?tX&BzTwT3l#w6Yca=4g(lqB=^_@l`jRnXcbl_DPug>YCY*A6|d?d9FTx=O#VFRnQ?RU=RROBCdb-SL!2Sa%Q|B6QMbBC=zRl4l{(W!0kH&{m(%ieng#{7n!#t78A*a6vP`1MIFOxvgqqeq;<yo1KhiBNi>dfnvHZ-J-g-gvT~I^B0<Bj_eB3(9x4G5#o_c5<~^!Qr+nDQFecOwR0~-$j2i`Kh%@gBHi5eHyN~X4&foU2eHZf9{H`TL}w4>@)J^DZXRzvd&*=IZA<!pS>8xC2ojzx-^b>pAP~aaNtya{h$0UWxNKB8f?9xEjS%%hsPa1YI?V-^+r&7j*pV>pt6ZycZdl1)I=1rTYx3L_TtoDtkjjfG^jW1~>ud3CLZ}PZM#ahCJ27tpVc3Y(NCIzXmSXSHDed5`gilK{FJMs<22OiypG|Ap2F;r4u3xpTL8gJ}4kef-pk@$UD=7{{>(Ub@Y|{HuGL=647EXV=8GC9mu@|-D2Y*7R?UPbMCAYICKOaa9`?~EQIHsS&$WMSA3NTz<QquSQ&+RX_YD#jL;I@6E##i(|`U3^Pv?h6JOo$}EfYxsh<N>Ib{Ux85kh^Mcti4$}6UE)pUNm1Vaj|*N(NIjFbAR7*QMk*8Zt;eoOnpbKzqO-Qm6^(}9#hu(0}o>(kRnb=Z8hyjz05SFfR8z%Ra_#?!|JAzA`fd*Q>ss7ck)Cfrs|xNgx1EPLnF<FVSKgW!?PSN*5=ZOt&0)|z8=)ar*79M0sjQr=3SK3brMwRla^%nVFb)YH&Xwma?^3a7V(Ck2JkF-O3qQTX4W)mCLxfMB8yrVyVNc_A!~k@6{kJ<KIkxLgCLv47Bp)5tqX8lm!a8*^XM9MA*R;rvxpquN<#><lN*zT1EQUEX}CM^ZNlJENg&xJM1-oG9jZc9MItII8U{*VRta7VR!}kLFpj2>dqoG-(e-t}X1U%rVrfo5dhLz7+LE~nmL6frc5n3_r7ac+P9)47o1Jts_&T_Bl-TkLnu7)#&#rnE8oE56Lw7V+gRWCDqgIxA?AvN$+l)0E(u~W}OS*N)DeXrK<|g}X*id3&-zC;a+SMvgg+`Sj*`^Xbl$Z7=_)}e*0#R*M+90CQi6&MtrZ`YuJs*Q|Z_65Y$^cE!x#pB-MHm{DY%t39$<Di*49V<Y{i;u0r6jM&cGhEKv5(Qnvm|Vsj>=PA8(8L#n-H09ZzD#=J)9$gR(T({1wL1$H&=cPsnd)n@7_5A0*A!`%tr(R+H9FL0R-g*Dt%&bQcR+uay~G+%TQ?}=8<qq(_Q$7M%%TdtHrq~;Dk`f?rcot(g;R@J(Pn7MBz+ODdsPie;$Q^>&_<Z)+uBsbv>@yL%FjiwRurb<$gZ30;Mhaay(R$70#7*l?~Ytlk0U{Md2u5YTa;EKdO#-_7Y;GCMX>k`Y2MbZg{o<Wkmh)CfcUoYih=>g0Po)9a2Iw8L_!OBpfr)!|rxm0Ejo6nEsB=aw>6Z=2_L+#Ao7{fYfthP~#5*G740*EpnB5{3zJYa*gP^IZSxgZ*9i*qq^7nL5fVSXJ2uza!VVsA}cxQg`WW$(}Y*0JWXiIS+3^1<j#DwZ*QpCw2mg-JM>^Lq_-F|?jC)<ftaLENv1az8(Hr@kLyW5bKlmS=|c0ANnxWog?tF!5{~R0nE75S9$)_z$3RhE9V*-^*~0bw+wo7d4#2Oa{W3l{@phIw=SJa)f#ATsdKGPY)+4XNNoIc87-y-)b1!-C6A-U<81PDN1i$O9Vol;dYk_%62(zxM=}?Ux;uP8}v!Z60^B0<(qjeHI1mg^bfhD>W3lyaiDkcJx8nq6zQrB`27?dewk-Ug+-BS*d&|X!w@XmLzIV-)Kjt*Y1!lNB;rK37mMs$fPZcMDQ+voUhsn)>|j9&F5vSM(;Rp8MWdcT4Qd@^$gH#r9~G&o4fwgVS6M@m0~DCsy9Os2hDhOdAyC|vzVI8D?^N>2!1j+>z*_jY<v%RLO1hunr>ZwZbv&GKKF-S8M#`uEbOg=A5joD!!H33Jq<(5|9YdfR-sSAe01Yc_I2v69ZHfVACfDg)tjZ)wyZeMr7?e4fq1O0&P(5Itr79t=v(W*ta$2_uL>Xat%KM9TbvYRswyXg?A2u*PZ4A~)wV;;W6tO>*)sY@*UV@n39-_F$I0Mbq)3w$q6?`1LGbEG{T=zw)b(<)|s@;&9=5sk><o^00Rrb74{9cGZ{-AruBx;s28JI|-n7D8o~A#*faDi&KJ4KiU;NOSsT`Jo((gw?ykkv<7zQJxM-MfIxg!hrE0{Us`E?Nl7Cgip>o-O@qQ-R@u(tvz&^p-d$juQJ#J}PIWDXSgR&1jwWeHF;u!}0EohFcYH<{2x?LZWbG%w7wRFarE-?f+|8Rz^r$FEdk`k=E_5T-@}(Q(uD|B(U7+0czd{*=Y@+d~j?2g6=9i<aZ7Mf?!~%~TY{SxJF4Rc$QuU!kx;XA-xI?i>L#-Ff9OHbJNCk*r;StBI+EvuLLc2+I<r=Bou&c%+MrzsRNdo@WweA-XLZA{%G6vFNQS76ZuZZ7$wE8eiF?y*%KJ4|qq*Wy<0gW&A^{iH0NrmoSl)w1D^IeNJ^?da`NeJ&*LNaVab<61PAv2}KT*!{DEx#!5w8?vJ(OrA_=|xFEeo|oO1P*cE+G2iU<#1!hgRHxu_gg8~LGJrJoPQh`7!G`}ta+UhNGq$jv*4mjuid4J<gur|$`EQRcPp@Y;Z&V}HqBJ!pf@nbdupVJ8g#s+(SX8gd_AieT(P|laeM_zSGp?i`e745N$5sW1D%VAU=O>{vqua5Hy7$I#p9?+iKBZu6c4#ze|Y5-Dy=~<g)*3vIk#Hn-oBGhhgz`V7Ur(GFc0i3Mub-p)$3k6^;ncRVsqP1pW>}}bgL8zmN#uUD$udXtu($0lp=ylRy8BQ2DOPInc3==jI7Uo;$1p8CBnYY37O!znvAbwdA9k?lk;eh<Lh_wZrJMue^h;sllKX=x$QVr?g$TB2ryX;(AiqzXEjep#V1Xx_tq_KWnAsH5}7$RL??^hg;&lu$bB)Zu0KaDxPR=Xixd?DY#^}tIbE+;TlCdNtS64Xh;;6%XGwSSD8&v&L|2woE;V5m;iP!doq#cd2@oy0zk+)A_UoS2Mq^uWm-y%M+GQ9F68;eI*RrovzfCfwirqEI@#`QX=%(_*N>-792u`jxkGwd!BTBcssc3)&Z5u*P#1)IuRs3Pv0^^bD(ex2Jwh7^J)`hR#3SL`1toSOLxK+k{R}*vf*i*+mnjZxUTUK^$AL-d$^rjR%kFTFqq*sojoAw&xMrlt`Hfe;^XXz^s>uObu&ikW^C?TjlzkK$qT!O(I0em%Eu4sSOF0Y9B0+O116B3ALZO7=&m%xb~ccJP0{lEP4pa1(`|K(r*&p-d$U;pdh|BwIr=Rf`3|N7HE{`K$w^mq66r+@vYfBJX-_?Q3J1cuaI`PF~?>wo#v-<`id^<Vtd|NbLh+iT@l_iZm3sBUz!7)7q0Zy&1R2OQP0$J>~e>Ed%g3SCXO#|ks=-RqKcl=P;2mEdPd$o@HlBu_urT{hUhHtTa0<Tyfr%T~o8V8QX9+h3ft#zy(ZD39%G(u?d=oMitMi7TMn#IJ7?7CfCN6{^?^&DH6Zs&m!p=mloZIMnrwzQ!WM;iVn*asFDLeEfmx@$=MOJRj<4Mq850(Y$7!<r~5*t0>_Ct)VNwQHQj>*K+HJO&u9VlCGs>QIr6A0A{j0x<GwG=D}~Nf|@&&IF@7SaoYjBmQ!G@T{Sq|-7Gxtqunr_!I0y5Y;B`x_yJQIN067lr&cfZY&+3GDgeahfB$eGclP-cF=*#NAdS$g85%};s@CGDRTu%XM>iI2t&D<K?X#aXGwc)xj8|-By~(@HcA#VSVarFCLFu8nF^<aY5G#(RECRq+X^r$q*@X4;l;!@_#Ck0b8YxulC~>2LqWWtd;EnNXHb^GQ1JH9qjnjYTM#gb+^}mYBz{!-7$J53&IoeU`(av7#?sG=;0`QI6?k7@%_t8u2^Ko|vpG6kbt%~(Z9KTg*EYCn@IWSR{iz*^C^KXNn18VR;AD*OT03B2Vqp0=O*%5Vv=Kw&uvPdcX8}9PZzvb<SC$U3wB!Qw|*Ge-GbSE+Vs5Trg61CHpdfVmt%AlY|t<tnReN>E&*3{tw^sYE+>KK@V>x%K&x#k+&YpH0d+1GiwrTN*G1HM8Y{+<0K(lrnr0+GM1;&BeW{3W<vA{~vcYNB*GYna8*oM|}fXyrpS0=;UTy8*W`!gjbF)>I?XY@G!LK>AgP3K~hSWZc9GT$yTR!ACtmz4kgJcy>m{Y%{(^ERHOqQO||W>sLM^pjgd%Xou)d1Gr%m=jO_)@Yjv4B4|CU`^T(>52slnW#M8Gdv?u$#m!QmmcV-F!OR1!3$oV+VDs<!1>FL(8eUKq0R*jr3J|)(RU2qB>n??F>uBmpiePKv%Eh~NF4tB^mMlOiIFTI%A8FA?mGZ2`L1?}jnUky;ci@ZX=b^qQjJ`gSx>$NL*IC8;(Zc*(Lqx7xZ$F$&7Zo1Veo@7v;JPO<;K?oV&ZwO0z}lndM%5f8o>Z;*Ozx)|WKO(o)gg%$i_^O>sE>&LG5Qf2;lw3OJmd;+hc+(<6{9l}-}R{A_|<dMj910B*B<&{Xg?X*VE{n9%^o<qHdn=NbmDcXL<@rveog1IFKcWHq0urgAeEx54(>+>3muEL^ekqGZnQ?)v(?$PlVS!m*a(obk{!~KyGB*5vGsgEX{N4J9~T^{dF-XrUgio|af)v>I6i-$R<46iLCW^pYVUNH<@8+b?G-WgkEGJ_v678s<4V|BnwWmwu7BhSzxV3NA9a817tYhjC;DVUvhzphSg5|2hYx-;($mu=f<BkE%i@vL6h$AKPwETCz)ri0=@)L@h}uy)fkuqdfb|lLnp>B@`BgI`MxE`Y{YIi=r9@^f^{W7aYlOVDzg5>gl-(Ndm8fWk)EqK*7??@{A^2W3%XVz_AJxd^XKl--LvtTxg}#Hj7_Eftx|U-EU4T(>w{C1SfdaS|;jd@UyOawaB=83zai?kIq>On|mohEDVm$AtOLm!Owd#B7o^APAw&mN=Oq9{-C$Rdp;hbY*aCWTzUPsJMUjg&%S|pqNi!g}T&J|1x!d;=Ggx-N3Kv&p1?k%UwH47N~^&{HMoZ9QhG)g(Tz*%Z(C;g~>6)#45n3|LnZ@+5+phIL3NtXu8i<ciED2}3q?%V|m>!;H#3doh6O`z~S?WdO-fTg7%tQ5ddmkVi-T|Uouvy7IsxI81HUiRW1ZT3D@MNq|!QXpqFx;<|mcxQjzEfPCj16HMjSKQ592bWsadsQnbhc6@)-n@cF-K_WWOZGm4V%}8c=9Sd6wyn$StMzoJ=NvL+uToF{Y%(hZTx@OyaQMplRPY=2@zofEWCB75vSYNMZqxObo$%cpXT63ix^cA}y8hkLT<p>3ImSI5Sa8Zkpb*X-e5&NP9j;*XPu*{tk`N04hxs6)<(c_K*oiZUO38o;V??sW7!O<htlP5=K#d-HC!6OYyBtd^3CH&v<OEmKS%;C^i)>ona`)Z1>#?xZh}i4m<5Q7dNy{7eMkhkJ2eCFFKv%nJJe-R`a?q|81OP<S4i#JOMOBgK7zz38_nGL`jzBxheMt>81@88@yutEnm#5S{TmVVI{I~G55+&{*pi%$nEmO&tTTWkjQmA@Rk_{~)R~hfmj*I9RGE*tUe*}i)SWm5YQ$hF{fEL&H(OEY>vUzVJ*sol+r33-yzTj2M-V#aLf~2ehuUS4Wra$Abn|RBEs&dW`ZToC!^D}JiP&4&lodOH?wf=9@Qwtc|mVANegrH#S_8{CzWK#$!Kx-VwB$Y{r;WBb1oxpk-l|9%=33^}EV}UZ%trdzD1$;Y!MQde^NvmgSy@_ywc0&7F4w2L9dR#3lmt`t(nBOyZkP+*s4W{`aU7gaPd$B+pVf-ZTJ7L37nJ6DDa$8^^j?;&8&#`Q<lvRzkMP9cyY>B(tYtJ6&1i&5;;@amxv^jLRhwhbqXt0(t1Dp7r=0V<0!YqNqn%I^D&uW0N-`hB9n0E7#$|w2I98w}`2qeUA%}m}li-3MxU9&W3;q83HfXVbJL+-&fcYK9RJ9`n)vWuhB`-hus$1g~LJF5?`Z>ibN&R?wNnx*KZ&$qhBHc#c#H$;qF^6N(?f(AvIV<$4Yw2BK@B|w5YqfSE04P3C20@J|zR1S`UykzatX^$q3><dbH2fTtwj<+PXK~U0qgd-K4q(Zpd$=_3RmAaCS=Ac?T-!diRK-OJ$3wQFQv%u)~vZLqBp_05-5}-UYct*`8t^6Dp?imtEbDz{B1`^_kc@#-v6!GX11b21`XI^CRQK$45629elAHB)Hnr!R^U6|or${KgHK?W$tx5^WGQGfBD>kk|W*9{GpSG=B8Ss2i0Eh!}HHJ}Nc$NBSEa0TsIt;b&*_F0qi*bZwSyrZ%_H?GX6R7T--sQ}+flByI3C@=Fj#19r{&iih`a8NtV%KWmynySX%!XE?I&Y-Fp8l)e}_q0WZOPsgrObmOlY6qeDv163=WlNRgFH2J7)}ugD?!^Q(i3eBX<w6e!`jCYl1Fk$!Cy;`WdsUsRAq9I!X6m)Sod}>81+V|48}$J>@WkI<evEkXG&K$(IJFj)s4<&xIXryF6@<90kC|FKvz#Ug-&-$I=8QBXiYFB83awH7);O=HU>qTw{+tZpX&-0Sv)1Blyjn-mv9EHJ&Z}zk{*Zs`9QdtSG*sPrRcN}=5-vU`w~o#%Fa`+b+DfYfG;!D(FX}>|7vCW`%xEZY@o)A{5WVV@AdVagiMb4pG+bbrLr!vZP?J14VKBSX%pH~~XAO3D;|bB;aEhv+Nky)-{+bHk9ZF-B4#1L%13o&MM_e^7*TJg2oOYp$RX1hS7_UZ>ENKg|%So5*ieXrsR_y(=BJFFLOJjsKudBl!62VuC8l-dYIBQ2`aLd_IRt*j?tvU@k{C8tPhktNj)3151&J^LuBO;^fQ4Ko~s^n5^Y4GkU&aYaDe|?rcHX6ZqSt=b1a8!-Y_weh~p$c4JR3-q_wX~&U_jyyH*&%K<mMhsyEu~<@1sW?qz-!>af0oUKhWzuY;+$;(<CukZvmfsginV$5|BM@`yrMm{y7&~-z>1l2@OPm{G=pd7Gk{&^Z{>IWfkE+`^=V#{Tl`4&1TQW9SMDAi@HTA)D!Ze*ZH<G3zK|#sj<x&1z!+cHNs>dLt$wL4-YtM#9h!kW$PYvSYp8k*mnvE~nvVWR^ik04t=Z9pH3uJsY>>29b(0kmWAz>@T`c?FL>;k(w4}zr8q<ZUj*<)OYs;bUVnL4yd#|wtu;cMN+Vm^YfQqpa4SuK&tIu|H?AKTFH<3waA@M0Efd14+TSaBsKXds&P|wUx{xvSDZDW~lSzeHmef3SWI-h0<)m~HlxQfbjZ3v$QN#SzFcfeeJN*Xj-4(;sMEC2xD3Es9rO;*`P;Fuz^=WWU*9##BO5Wt%>fYogJLIv{HC>!=BXUSr@-rE=-T1PdmB!qP>85UWdx$z`2#opO6u*zt#_2m)bF$0qFD)Z^;KxGPu&xE9}lW9%@s0+!xuZ(fx*2kUMDi9(vvGW$uuZ|ng*|J1=YhpSO+GtfKWcMWA9VDie(it2bw+gjSezv9(mycxZ3Y5KJz#~|8!>gxYz)FI3xsOhgD0qKcf$^`b=({D58neSAIu-J0L4CFWrkBdKT$gESdS^@BT|5kwJ~{>%Hin@x^gCng?6Z2;G2gD`pShTL%BPx;j@d}wV`;nI>M?%G$z?JI++HuPF~sVsX3XPV)0|}0R0171ID~o>h`pZsj2hY-`zcg<w=&b}XtG+*-mg=vS%JP~`Y36>P6~Vao<?%L^-C+i@>)uV<;hApR&NM#j0w>!=N`C7=U<2kqzc~qjaa`}6(fFCAS->cVvq|S<32l2>z=EIW@<(wg#k<IfXu{uy=`ZwS$fxTZLZo@CYYmnmPZ|*_2d`Jx!o)nqUMZXVJ`8h*i@hOe>~7vV|saa9BWoA`1_Rl-1SzRH7>f>EDWx=N!mBq?%o270PbFc(0OchRs>o7wE#1&71(AvkoMUkS?Nqe5SxM!6OonGt4itQW0j=M&-z#+jZc1eV>zU}?b>(Br<y^v<OfV6oAtR&=&NQD^=FNf#8;OOlu1=gx8&BVA`Tq}gaP%++q~6exL2q`^>a#$=3`-@yy1tocS4y9Qa)mG)xmv?GPSek5r_?OXu5IK6x+m#ezsajm~HM9)U#qPgFZxO4Lbm30oVm%4FT|x=)CnS>@A(jpX0~gfsbWeiB!%YM#_clO=F;ShlbwH*;CU_bI=<?wtArnieQJr0N3+-1?<$Zu#&48z1m9kzPGsJu^`jXRB`&wQZ&$4G#c*;R>@1QqCuUWQT$7<pmX0~b!X{H6(k6(YZfxX2g>QFq4HV56I(4rcNNhZ`&olBT_jJf)0cs`=7UtmOE=v;q-~%^0|d{uJ(_TMMw-hlu&$0aaNdS#XiJu(;CVVl?iI_}`YOK9d$F65?K**kvx+%4ShvVj2MgAx=vz6*kIcVwp?-13v8)Dr;a5(_8GEO3)6>#0{T0u>HCbP2LK6h``EHzgmz@+OwTR^gT^YN$NQBe~<%X&c*ijcpSLIjhW>Z#oO%(k^lG6nGzlEuVSv~x<IHQyCb}(DbyY&A%%1h^Uqho@npEdRCOoOMZ;*K#%tp$?w6}+e1x^){~Nc<~F2HJH>CTC5aO3eg&zQnM-$ZM;?XD-kRm@^x^=kHKlOe7ho!UD(v0|sC9Ls>%~>uv)HeR=-sfyx8BXy&AI_EQT=u!f)BJ3mdBH=K{Z#Jq~aa%S1VHb@Y569}@_2vCoXvARWKK5|I-%=qeHr+mUgkW}Og*X*gc|0pO`(`%r#{KSyg4n^#^LHV1(4xQo0U)P!2%2=jTfQs)e2oFjA-SoRqK&P;^^-v=c^}6W7U8)YZ1loHiHkCwFh;of)^TO28q%rQ3QB(F&6-7-pN9U{3fFo05KNdD#;O|~<Kxe*n4!7~n?yR?RerkOuQMls-#$qa2JmyMY0T<pNs3NnDFk2mouX0$greycEMu(JtjSvP8>7~%w9s08!qv}4CVLRw+2Vo7;e0B6pAt4zBYM#4EEZ;i!6R`JzY*I6v6-w26@a-_`4$9;tX}#`+tP_L6PtOWuIs>8pIY)=`DmE%1=UijNUZ;7G$1TDNk8AV}R!(&#ziJB4H?)>^(t_dKi$lHJmfxHpsm<g_vf6(Pj%JG}w=D%<3s_qR==XI%_)`xG@Vc%*j}a+SjlKlRd*O|W;~Q)`+FNSwscpo^Yj<C_>0Pg_-LxqRteXGT^o}yKq!Wk-;o`EFKkMR$8+lm*)g+I)?d`j0SmUH#&obAQGTXw^)Rjt|e;`;ZDMt=rZ&a~7E|PfJG1_-Kqy;#?PI1?qxs1Lv#)W@)T~<A%tMrh&Tx$20{DkqK)#c$pBlG%(Xe0U|+5?+Log8tM&%&yz297aW%@>&}`*y6MiAH(6MwP2MYar7+e%4%kwD(k4*ucEngy9+x2|o_Rd#%w<dr?A3=NxNLM9D1660sa@=i`%faA|C7WHDV*6mlSb>UM$<++TH{fHpB4Ymk1_Ig@5Zg@9y?yAJeGBbV1Qsw23hm6x>Zr^0@|sEX6K947?P$8l-e4jCi#mh5*6w*<rtpuOy1t&XHGEqOOQnC;r#(QG9s&0_u^k?eicu=wiSQiiamP88VT$zf<or^by%rlv^SYyW|4R9WedxlYJ^yq@m*{}p9)4`UT5Al|iPXfhODd)2LHuh@!UrM%kFd*_R2V~$=R=UA4*CZ&RSwe(tuxWi11?5vr3<?u9q-&)1rZ8!hSPB}(xX4*Henhvv>0;l9^D#dJPrY$+Z=GPn)d9*J_Cu2gHTxT5~cGQKLS8X+40*6eY*7{X1s_Ha~SlHve)alS5pV8Js_6PzXLiWc{xd`!AtV}m#(K4`@DqaPuGDfJ@LwlPIM2XgWXK65>Xf3D|HpBa^jAXJ3qxY%9(x@Opc5aNegic=qvCT*fwBW{z8izY3*zQ_Fe&|~c33_#{mCIUy<3s4`CjK=c;#+gmiPiRVIZs#1cXk9zS%PNex;5L1F?(~b!9r~g3|PbP=?on$#f~~<f?VVc?3Je_dBp{5yNi5yF2an7UcX(!^A9M?$U?z{1A(DmcegIxc8$7QHnP;wIx>maj7zu!LvEb~9C9N&6nBO(^`=Vh!;X~k7cJGAU`kzvfMtlrDgm(vPWakrFH38<_{`Tuq6Tm_iz)#;?&W5_W{yL7YBYA0JZjmlPJ|*%tb);j;Y;(DSM7Ujzf<M$+W3pML0B~CT|(qW<#Wwjhtq!5p7o+crrtY1>Z;_AVBqL5*RwXHI{QXdoSm|&qf!5V_95@lECz+a!LLKC$D%!N+7OL1$28llQpvM}liQ>swZkPXison<Si%!eX<78c>e)duiBcK}l?!`)zoQAyWt>npxeaoy=)@i3th-3=@ZxJro((n8p4Hfw7bqkcaZkm02LUPxjZopB<AZtD^?=h?e<%v6U2cLxst+W9PDBUR>u@bY>`M806(|J1%AV*vNxg6;cxj-FUA^<+3J2aRBb;6kYupYGV<L?v4By?zInUaNx`CAMo$FdxFl->0_h_FVv!tLS)6Yr|e3r3r94>IBO@2p-I7iL)N0%J4M3U)(+-oFEN2i7;xlp%4y@_w7siSM4wb?F{e!0kQ(u{n5!P_q&X0QR<>%9p%lkVeruA7`+y_ZLo0#L4DwVko_bm-D@ZC?}0Mw{9C`klP<%-ZqkeBA3=Yon|q-AB!K%NweRA#CDTWYt!bmQ@Ge-)&GpMfE1`xy+#}I2e6|SLbYB<5zl8fiy}B!GDckjEKJ5C&hy9=<LpJW5a_&&~c=Qx?{0lOpAK|$i04HEUU+G(X7$E95!?{a<<t%2jjI8y=2&y>g<r$x5oFxieDA#FRF3bkI04kbY{_ZEVnEZMY+2l#l)(2GKf~?7&THwyzcyj0=JKff+u$MaqXNm$T1gTVX}m;YdVaeMr>#MQKi?Aj0ZBV>DS_w8VPi>!j(k9kb|S<RB9it?V@b$y3HN_ikkE6LtUP&H|iFyebJO>&7kX8FB@+xxMfX}H9#USv2m(@JTZNR4>o~5UTe@|!DYuvq7h;lG;}04(f>{(sWJn+;3Km0sd}nNvL7x*S%0}W%a6jX)4NLPs<8MdSL(wQKFo1BYrcb_fZ;AK4?P#q5PF3!g_~Ogl`Y#6I424*e|d|5?@jB-4?uUU(Lj7HSdrO%PSKppYrUIv${+1INsik6Xi7;ccyx$Rg;|}k`(7LOCG0azwaE&TBA#6R_FE^8yj@u1c_JDUl1`*jsF2C&y;j`jZo|&qU0rQpx>9!;^zA+U9lcW};n&&Q&Ed$8R%3^gWA*_)1L&?sc%7MT3G`CmvY9G~V26wC&*@ehM>&1gRkQkZ47anO8mHxo&>f{U+}L2&a-~=~mezosUe=<5ku7=q+;tPtNk5mHqNl$XW-*Yj_LghpNNw4#vpzAR1`#ILS3^NM(F4KE*bg25qacm*rrC^@_lc!n%M*|UbW!?K=8fnDj;k}KB;{>S2?BkyM%e3sv~^lGbLCNjR$1{AA&tY%(RoyN`}ti3V753~8Ua#lDMI*$7`A^4RV%S-*4-wU6T(V_xi|)8U28Z#kkw(0u&`jFQ!%HSgnAQkrE?kU=QF|JM>}39(zF139o6<G%vwb-D5C)Paz^;?38RbLu$N!#YcEq%6(9}~Xm`KQWlY4z#o||sb$4Qcn93ikVh!3^Oj126!$sA=9RH=+c7ulQkn~?>IRPs$xUTB2&yGahe`^~nKHH|Q*rjIR+UZI(tF5=9!?BAyN72!zqYG+tVX$v!A!}kVIV_Dr%~q>I^I+=R&nEAxqo4*w=ZE(eX8AzHWq9oPC5fxSUvuxd+g;Z(H$6H*TLIsVVT&n=5kh9o$H%V<XRj)u*0YE8oYW1(X1A%BIAm{UE|Gle74T3%*~Z3L2hI&&l_y=tch^p?#vc+g3H{{e3H>0kKc8PSzUy};A()zFfcAOExYot<5yC#xE_B1xYxZyvn0FMaYEze3dpGO1Vul}+Blo+Wo@A``{bso*$LlS!FJj}Xa{xLzI}Gcs{Ef&4##lcMgOD_kYEoxd_fKU@71MpKsMbV}54)DfEeURAFivCn_O)g0Q@guYYyT+?U2b%5v3NrW>Jf?KS#<bS?A^7q0r=9<d3=I)6?ggx1?TS$zWb@!+?pqPn<&<S(`>JrNWDcN+mZb`8T(cG!JfOHd89a4c+$LTDmpOcpmR4B{8;>>#b+`5x4xBEHS7+DWN_u6u&|1sq$#tlOMHRZargLl&$-5^UERNIL-{`#fKuZlob6E;g+`;}Z?r4?1eGaaEU%yno@VE6)s5(BcdO$K_QL<22Q*h&zI>st&aG{C(}l3e)x50gm|Jr+x}JN@$iWR8t4;ED_WIL-6na2yirpO$^sS1oBwT|qjh+2^8`Pq+z=B$~=4m$u0pnXn9Biw9-rm59DD!XkHB<wGrwMPjKp7+`ukFrA1>l_hqBKu+&0FM^PJtQaB*_15^iso0dzDfbYrAS=xGM^zOUtqQT%#Zj^HuP!=@#FbC`5J3`p%gdRnpYewgv(}i2o18(^H*fx1zIS-kJeB?~<k+l4fy9L0SN$VSR6w#gnog?W67kqaOQw78x3rCtP`E=Q7WlbGEo=`Uge<GQFM2i)xGObasHOrl(PNAP1qVvVmE|wNAYq8#Ok}c}H0$32|8E@@<Y)zNBK66Y1U2t5}5`4i=)QL$?s6<{=f-?Unz%=4r}yJ$%r!vLfej>kjXj8hVU<btv^+zxuq^!9&-2*e@V-$MWs1!|n#D$U*4@pZ5Fc8Z`MXGsC~yu-8k_>+@RH73@TD?T6iDl%}3I-NF;}`YT^ybz#1yBrYUzhIoluskYz@3rbI|0f9C(!2>#Kn{$k(IzRiYcbgs?{g+Jes^My<vwS7-LXoutR&ggmLo_z93(X)2NozofB@mvd3=Y+-oo70~_kO{z`8M7h$ZQzvG|4TS8LXo4sl$!xo8X9eQklX9_*|LVD9r{-$TcXEeWh3YeD(Cl3RE7{iLuA4yjyLX(JP{oilfe&TygK7E;sxlE}Gg{1w_4iO%HKpLpJ{w-;Tv^fRw#JsB_t7i1}yvGCJsG{VoZS8KCArZk=UK>s}F3d1}3J5SKOl+`<SDmD}hMoMrb8v-9q;93x6x+lWGEDPsr?N_K0fDbsSf^ve8ZyEAn_bOXC5%AnjkC|P}vtwTa7HCS_?ESh-zboMfE*DMydDAJ#_V3uz&+@etZuhp7z>0JKjHcpkI?c9GIwIHk@+iq_8*)ea|*KrKe!@G_ayswxnp>@rggt?0p3n~XP4{=0)L;vaI$8a=@9A9P0r-()Yk1nd)D~RThN#Hwpyn`&8p(~c8+fPpk2g*@*^lIs7sq(h15bqK&mr}X6F?*;|O-R)&jpoMD;=EIS>P+W@5IyK=xp=k}Dtfnr1m5DcoE_iQ1d{N%ZH^9D#AE6dU1ft!ijYAZ$%MOCPfH&swybjMVETd%_&qyD-S}9`yg>v^$)=brM{|439w~9wBfJ}`P<YKTE&j@LVJii$5_Lr9uX<Jqyp+h(qIUrg_CNFyvjPmPkh{ECil$}$Tk>O#TYx&Miu#?AQJWM8sZE})=`d<g&w*koxc0BJeam}(YgXS;4_|w{__>>SNRxIny;jvD_v!S3PRr&zIy{7d@?O{17E(k<wBEHI@tJDvh0QGKP?l^pn{i)IDw8`mJRQrmh3H=6rX2}t-WDRNWj$TZ=Fx*?h{fILU*|%Om?an^kwcXcb3M1KL*3==N4Z0z))DOnUc?Z+Y7eOW>83Wlg?-U)NczR9Xq%4`M5WyT$<mMEL5F?%ln?NAHlBF*uBia^@8*3k?`?a5OEVeXqfI}JLA9mKXYasl6r`=Q3?O;Pq^;0xh`MQF4(;9e%^4UkFpN8^zd=j$i3*L*@*V1KrbUm!&gA>7;f7>W-}$M@&o(<95)Th)v;asM{cdw?I62(4&MGJWr~YYh?X$BZu|(=%yfUncMu}oH$n0DWw0ozemRdl$Bx&u~l<a~{?SZp+G&LS*3HGpR#Y`ZWLz%HnM32t9hvT|)kJ^wdX^r05sLkN>OWWa|^^|m|CK<J(_(6>*Iaq<x{lKT@=nLcdPqRTKn1(agtjGG#@&Rh6vTIfz9hC?@t1z`J$9ldoshKs_IqQk*2Ewwq>qgWSnx(Z4`qx*xi!q^M4oKDEV)a!L32BD83XG1xvRg?7u}<2t#VHYU47<oB;dJdq3Q$Bge}%R%J4g2*?UOWoz0|3GRz7TVEKwa%!(N}KRxN8-%iVI>BYW1w?L*+#Q><6HS#;OxrCog}EWP;+3t}Cy+SvtrO<y3VUm4Q)??*ZMoxQn>ex1*@QqJ}>c3Wt4?s2x?S;ur7M<R(1mRN0EmU!rR1|5FIpx(2l6V<(nr{GCMB`g3*z`F746-FILS5jv`UPYrS!makW<EQ}_c~V2U^x)}$i#leaGC&%2l$WVQh0s50P7ojtI$Fb~)P;s<Gu$}9`<empsefB74=%-RX`aihn1yzA;9u2_Qsk<|9t^+w5_aHqe)4Z|s;QH&SxF*ac4xFf*ORUMsgFr_gGNJxXp)IM6}Fk0MuWZ8u7X=E(<jn4RFvAO%+4_Dw3E(NZQI$YtWRAB7|hNdeU}=R$54lP)H+Mi$I+6LMQ5+K#Z2qO${RiKCMK3=Hb<r1TXSj`)tYHKYv+wTL%J&A)er&Y>tWV=Vt?DzB$IYQSGx6E{2eW8Sm!bBl%W+~n575KZWleKQd^G>Z@greIyHA~=I<?EY*v1x{n``&G)K|PC-2z!Q(PqjQLlU-5jm}K=?RSGN(61zYOaI)>}FW7*A`lpCzfOO&yIg{S}Hh16=0DiYkz8>&>ZLOXn|Hy=FO~z7ky~G$Wa{xRJT4?VRjR)VVbjXu4^vIfY+%>G%B{|4TeVeA!f@TjM^vw)N5F9`a*9H{#Q!_#@hUtNwN)wt_^Ctb$C}DWT-K$tFITrpQ^(}J18>yMnU(KL%{0Zyr))W0y(&c|6wobk3DXOq#_Hm<kTFi%_;dX1ZR5-Jj_lv>vh+x=B|FNV=1MKD><bgJC5H<v4bDZ&i`brdao+;tau7#jP}_6;8CF7sYqy)FHqu6C6=y(t>&(_h|^L)j&JkP1|aD0z*RHulg?6jDKwi^r3;nPBO<q+qJr<V6?4V)&i6ho1!9Li)Itn^^YZV}Vq-aq*G*y4MuZ7t9Wo5sZmRy(;O?%=GgB{S#PpWb4jl|y3s1vbRBuL&FQ;AhVzq%}zd!1D*+BzOBhdZ_HuZI8;HaSGE>YGX%qrEeFfin5dZNEtXG>py<62|zO0VWoVjy}T4hinbS)o2RN%JF26u?VR4R^}Mx42nfP0_tNNTyjK6IuS1ZGtda*DAE!qeR1NjoxyhAm5vyeKnE92w5PosUV#pyC||6#O$uY@9>6mDfI8XIs}TQvwpNr!Ohr*7O+jFrUO)Nlc+>IFc5b9^5#2Not$Z*7M*ZFR>uzkRXBT1HMQ5XRN~gLg<3bAxgiBmBd;E1$0AESKs|7-TB?@YA)P~)n6;sk{&A;t9Xu<iEGk|{)6QlG!T}cGgG|h3m(z?HmhdL>>ZhKb78Bmx5akli_O0x`-CxkcFScXT^=dTC?Wk-Sm@JOz?1+A4;5~JD-<P$o*i_1rOdr{bJ4Q{hipoQLkP9dr#nDn#On$sd-6%S?6L!0bq{EbqEL4$--^$<h26VVO_4+LVwF)<e7Rx^aNnXRXQ&mQ}&XvFGAKh(Gbi_wulx^7gXr!IBr-ECdAPHx+t~5>bDk-&iV!;a2O|+%ZP1%z11*;jNq7e11<KfC)I%^32)j>tm1W%l<>giyr^Or_1bLU_#w_e6d$6}Dew8!H2Z=DG5dqZ`yS+{zX643Fws2jTEyMk(B)C#X<2uO&`w96~(;e^k;wFeO7*VJC-v$Z3Z=YGFP3QsCLvHHdG`60rbl?56yeJquvUI+&UeH6?NQy=k|&ywpIjGn)?peo%eIO_QD(|KAXtis8=SQD+R`VBR2mYeNw^Wy68u3dEdBaStZx=Vnv2|BsCUIU|+!+Wi;R|wUAm+E6a^CmaR3N?S=t~-k)Hux<2Rbei8y}fTHux{#_r0>5Y+>g>SYBRUI0-WGmzgd6gSpFFxNRlSpg$7EBJ7lS=euGElP>dsWyVSGBFqIy1bK|X@(X&3+)B_#${xw=+yd4@*Se}a9u7n8@7h>F8_pf}FZWJB_fxH(*fh3;rxz0kMqPsSYFuXM%vC2&M>BU6pG)JeDotnA>g|gwFPUqDZ8%137o{tW8xoBfMPNa?eiYnfM3+)FFm>p@t`&)tPoVnhNz%|;BxCf!)Y>M?(F?P4j?J6*6WNXKGRwJ*-EuXny`_)j?QLNjjG7=3`?Kp}cvI@KF_INCudRzVU2kL3y-rGj^j}F;`M>?6KO>=cB1v@Lb938%+K_!v6d;N1T7EF&$*GTA}RW%A3EcAHQ<LKB(vknrtl1F95PR`jr3w^qDLm#Xp+SN4O?dq`x771+|3fmvkCwZ%EPvLd^91@k|6FR?k$f0{}O+s6)8fT0;BVAh+d1iwkpLS-=HfjTm2ShA?H?*<Dq+6J6q5J{|bvxyaZ*<MkKx1^q;>J^K>)UnY3xhyW#buf@iE0VreRmx@4YY(Nds73;B&bWw!-%6}<tnjx4zvH5N@iA`(z1L}701z8@_ler&Qoo3HJ7h)5a9<7$~;4)t@{vd4-;P?z7S*Ni!`K3#9VD&%}ShfwIO=}LODH|vd^x*dV9EKmpWg4@e_QmK3sZGg#SjXUwEobV5^RW@zl~3%B+$>zxq0&;H-j<UnH#OY2LUHKHap^bY&6^dlw&;vG99S!tT3PV=zQS5v8S(0#GX4x`t=Y1yuZ>_kDX51%QhO96{k-*%TI{VI0&P?SoLd`BJBwt@A)2d4wBJrQDq&_mBqi^&wKM$#`}PCnz%;uiA(FNTN6?u=I5`wUI}i_OuxJZCucj@UiK1DTX<T4w?t;b`Oe?Jd%3RNG^tbzqe^xO6{ySen(0%r>&{>S&AtP)-*M9CTN6N?$;aOs}cWmEbzjlzjt|RqEO5#de3rt&l=;L%^R+cv#-|gtkENsqm0%{_dv36!x8}3j4(s*IkX-1mnD<L2RX~aUd;5_c^qe5sIJa|9UXcz>m!XZzB0hm4ch%~mP%6Kd9*z1_^DJan+)sdY_+>H(;JHwv-D^CQ8rpR)~ND6&+Hh}!c4~ZX-;%XXO%usrV@O)f(n|7mwmOYR{P$SLXRzaZFe(8ei7&LAu{<AE&S+w^OV|VvY1b~cLFY+S%)&v3RO;FN^;@ztLB_)T%$gZ<$Ou+{dQoyJEMFpUHgXuW>*F*50A6x*URF7LM8i8kg&;SRo4}WneV`ra5Q%qtk7Dq!p`1$fHrKrG<(F7Z3!?AK*L}f{j{oE#Q&>cskpcB`Jd85WvT|7D)uV3Icl<AGCzfN(<{pItKMWP4S}_Es{EnW2994H5J?uWF3HJ`##P?$W0@aS@~{SQ@#?Fyc|+|}%N}>s;%Zdc!L*>m3~)Q1IsS-NOBh%>Y`G=N2oFgXH~<u>>vEmbn8~Ahwo!l<aa9_Jg#jDh7i07;W3unpGsNw|QIvv?cCEL%5Q-<#y(KDr-i7@R0ad=ywL^sDb5|SlW=YLe`ds-pmJF=X%OUWr>A-SfI6C>FU|^|IzDM;P9ePxnkltwLJk@jTD+cf_pC`2UW7Q(+1K<-m@wb=(47CY??rP;(V=3F443D#vvaKH5gT{aqiy0MtfqNN)wS(n4w(9yi`ov_Evye<JHOz9@+sgqQYgF#w_;yzwgfNxo^(#CDZy`7%pMAd*UvS}|>K$*_CWmdam!ex7cB^djfCJVgwR9f|>b`f%lEZ<ODUqib{{W@M6iW^6nC5HAP>E##=R^fxjdp9#qGSJPmd%cqL4WkXsAJc-<GS8J(8ZQ}YrChzf`r<A`T;YK_VUKHB<@a+D$6s0)Vw<si#E;xMHsZj;hoBIH${aB^Dw4`B{`uUWt_=i^0af&!RyKD4!A3Kpk3jE4KqZOebxxUT5F8%{!xilwZ#R5nnPfRw3?g^CvUZ=wVLJ*f%AiCw=c`Ddx`Qol(n6;dZO>Ba1~J-=w#>|3PTCkHDRwaf{uesZ7iZExPxi~gm5iy5oY%_7+`Z&(J`FiTNB8{?#?-~TEKr(4xZn~#-RTz5LW8iI+kcPdjYm*Rx<ajSxwjb$NU8=qUyWriCXT{S4ZvgA;!JrW^2d*Zr;Aow4bYKS4T@gHrndwL|twLWsHMrM5_OdX*D}k)TN~<-&K&!fWUYI8}@En>QiBxbR6XQ{(3aO?R6OZUgZxI+2AcKC+U*b7)~sWuk5)hpRK;%cg6f*pRy=Aaa^OOIO-opQn;3LUs;NF(lQAG&(?VNtFFI;BJN+BWp!wGKORryy4;llE+E}cM>WvGy>0W`y`9j-4)t2<ICE`{)BLs39JN`ZfGi&8+kV$#_M+VByfP$##`Z+h{TLZHnp526i!vmuh;`S+`jI$v^fc$EG3wQFH2M41SYqqQo5`M5iD_BP+8AG*Bt7cC*72-&ed)+QSK|$Wr|N#2^DglW&4uXuv;b_E<)^!rQ<(3$W;TqHtn`;UoM-lM(@n8-tS-FIu2b-I7J=xvbfiGlpL@~>SV&gvC_AQ8gR%wmPbtY5;7{$kn~hX<NJ?0|b5Xt_&kBR(?#4W%KA3gpz6!-$9firuQNXQT!&%GbQK}(>CComvwV>36$O^Ypl_FGqnD47*MWFA99+SHE@!OfKx!SI7D#5D{_UXKH1d5M~Ty3lec1g37tB{uab~y&)qPA3%CLn5lUGL(z^==~$pjWyJva?7gx|XC*t%%kBo();-|LJtrFhRgi$5;*Bipm%}q4F)cquvPBnyPc(;xwJOOe<Dj4vx(=(?zM(Db$wyYRzANUk6j=%+GFL{REWJ+OXBxPwn3AU!A%d^lfI^eML!3TqzrTe`&^ckzDIG-tJpux~B%I7(uJW0!1!9$$<H4qC-AZlZc~p`qYv-03Zicv1crAIb4i)4QU+ZbnbsdxL?Vj(Z2O!Z3l8xKuYibmW7dL-l@BK_1a<`O002K1LL<gEk`9%HS~5Xch1yVHmsJH1ankxvnZxYVsxuoe=Wtw-d0iP!7fg>O>z`CUl>G<zrVWK!JSvVSIay2zJV|2FY)&}RxN-1;ff)TBScZrp9J>u54xz`u*hGkPX&86FT1rmplayQyxQp|7%qkVAm%b*L}AJ}20C={Y$a)zi0L|)=rlTi>r#fkYe*CTm$|>UVB&Cg5EaUpfmOE(3HB^VN#taZyt0_RbTH&u%adoBaJfQBVCrW5^>Rjz<SSYU@?yP@j--8X0unSkyeJ<Ol||zRAXn};atpIhUgfnc1}@L~nk_>weYmf#(tDk;>WL2)zGVru_xzPQcWO?jLw62gneQm2i%yNG33hN`-p+Tcz7Q15Em^(1#sylKQJ<J{pO^}n+In@|gy9hy|I1C+bws9RP*H6@7&yGYNZ`@NELdxF<N?+|O>3q*@m=g>taAT`G=Emi;f2vDu!`??n195bz0-!Evq$~i5E~jn8F)I9Qee}lH8{TVk&fCcu+H1t?)oLBc<k1a9r(hdf1QQZg37@Xg_VS>UR`-U4>$-V8x<2l77M~0few!YavyzsPrWD{_cFygcK9m5!tA-#6}d`BB(sNdLf5|1E1+9z@^E(#)hC<%%GDu<b-Ju+tbA1OR|3XkfeWxC^=zUpU>0kykMP@ihu5vIvM-+rWNEof0kGQ8`dk>Z6zk<F9;<fz8xhOLty|#iPz%?^uqK_#Si7jPhUT$X)Pgk{r4*3%U%OWkF$+|7P9dnYEqD@XxCXA_U2+?0YKPRmHFs^;>)hP-OnzBdH6mYDC>>)CTSipCWMj0|oR|~<lfeDX-Snw~_*l+z4B|G{?bL8{J(t`)dW(IC`q^!FoNY)f2Vea7+C|a1Qsy|~-yeA)uL1O3Vt^&e!8)v7YY>yvcB9ba*;#CO5p`@gezjx7kV8!OW&XOnHMtq-N@l-pV3N`Io*Wlh8+9nT{GL%&qot;?DUY?qJC`3xXVH-6m`b~N`fMNZU+cMf6a_<{Lwc6=$zWd!FT`oa?uK*$H!N?x7zi~z9Gp&3q;6Vc(M5$o2x!exn`w1mt^T1pmnV|=2U`84>7&jRhzxiZ-Y(UWroEBH>{YHh=jw4tAxcfHk#E5a1!%Ef=_Qk=qoYtRmd(tQj>g)rgU6Tm7LMMxLM@#LpY6RKj)vG~iS`a&w0duoazlC$=$O;aHp3UcpBCHpT85r$%8?o9XGaL$#rrfp&%)Kd_+rmGVqjcUsN-6>s3+2N3HIN+uZ~|IDrl#Fy!}|fSJFDQ%hB54+}mZZX7XKxiL-+ygd~2-Uybwb+Ue@uy;XTIqwPF*{+mm#>+i0z3r!mM780+*Y`RuTLWL@jo1s(t0VIEos$lpBOv<RZ`p~ysraX0;<a+NK%J<ZTv;1h`5k#Z&Z*bhbk*t`^y9P#7X8yR6^VV0@Z4~prv1#Q}&vJb(>g8m2a~s15Qlzk(m0z*3n7VOS)u^iM0u|u5ReyMDouk9{x3kS~M|@|~FP2v0r!I2cFT?dE@ZncuOv|o}Vp`c$T?N=W8gpl)@z34aw6oeW&ZF;IwzDG(uO?#kaM8p<tb`x73Ckvfs>7T(ROo`?wRQxk9lxp_tQlzt82PLw*)uTOT7N<my%taVrv|lZD)eh$`Vt+}nR8jHEQq;{i9~=x`X7Cud(BifWwKgR698YX2ybT?lfGc;A$gxwSsfkl_tZWAsmJn9n=a2+O(A!MwODBCZ<RndhC?+|9(FZH6ukQywpzIj|47UaFIKA-3^R4zN^}r6&Q_OoQxj%kAEVvqv-4-_V$^w=C|9)lYvk`y_b<Ca&ta@;Y;SjXfs^-B!<;e(?hd&|`d1Gq3b5FTgE(9gmBOW0Kj&yZE?=Wi#UAPu5}rQP|8~cB)s#~%tfXt*qOn7p_|$J}<qAr(t7HdKuiq97fSoLnzIh?nB@`Sr<zL9(n$FWXUovlpw&O-i$N=l#OHlWUF9QF!xEnuQ2kJbGc)PDwA2zF`%a!siPZYAp0#5DzB6-_@g5fJjbc~ze^mDen8}+8ij_N7US7|y<epK#jbt;ckZK_$Hn&`FXv#f_(+Wzp@wLVB(ICj^sNLV7t>Gp0v;kOaI@4Y3t-u1w|C0BHw!=r?0=kx2lbn@b}?Yg7KSG4UH>o-9A_=rScd)Mzcdngw^Hvp-MXSZo%t=hXo?(>_?^rYd>THe-$e>29S0($G+T=~pga>iK)!`f6gA#&1GrOl16YniI&yXj7=x@!E^I9)azs=RL0QI_#rdnwfpfm0ja9E{FV{^}dp$xRecHqVgqt#KXFisS1@!G{fX+cb4CM}yY~SV8mNYtU(DU(3%IA)Sy0PP6|)7e->aZgm@{k9M!5^y{G2MP`z`nmA19b*?V|y(XF)JuCb@EnO)L@Qdmnrg<oRHX&Z@ncT`YGX!svSbLD)VITT1r{*cqk^+eV#N828M{T3&f82*P)#qD;hy>o-ONXFLUMUlIy*d~!ev$^B{8rk!a*3OZT6>>v(GIsj3nw(}+3JoT#Y(@gl>Pg+w!USLWI9^>+!(rST-=qkaHI{Tjj!UZ2QxbI?llAfPfpix{)T<VV}=fqU8veRe7D`>j#T|+@*o{i*Kq3*?o<m)2Y9SOsjbR71W4itD)!9fTwjH%NJ*pUg}JB-U23?RX=`De)OdjMWtxIZL{0UU>RLy;AG(VUlGB1&oT-B%&y~s@2hTmn3z1|<2A}hnhE%***Q7Z&4vstRteqJ~OpV4l&v7HDi~d)ripxUzQ6j0)w@rNNbjX+((`9eO>>Q#Vmb*i4Z({mcn#Eh9dHV==^UWPbwEud;UscJY>}q=N+uPoRvfW82v?LU3m1_6#R$ppGeD7IB`}1oo0l2D>Cvz)Q9oTH~7)+8+Q0wr(Lt|jnPxQVkbbJh~ArH|XV*%wt<GKU2<VT~+g%O!(SPA7~<yT^_EsIki<1ogy14!G~wsro9V!vZ^vTUQJWJiT!LMi8({M~C9kIWy5kwnw%H!im2=DKXwq$h?4>?oSMn5}16lG!EfNK`(F8RVn@2?6$PD&KMwPnTw2Nmxe2UN7V|AIl(gUIA>c=jdzQIOOcC`Ajs`Dzc;VQ0+&7-j!~ASDhGrZwCmpK*rkf9c#RZf{}u#5Q*um5OO06saW`Z{aOUzQ*)i+7E1gNCF*6T_3r~z>07&?uj#2dQe4aND2|R-CMX#7Q$<#ih|uNN7lxx<1&Fw&O!oF=e<RFrU%H!X<(C`Tse)kt>f!gdK7>rdpc%&Br(T>C%S_?o5k%hHjNRs=l*^y1qeR8}>YfYu9(Y{WzC8BEg86w(e3e_izr|KvOD%*1lh9xps2Aa=GgX^hdflaS@G1f;j&j=>MbW1*tK@<%Hxvi-Na`}EaC;@X;sY*H?U&EHVgx~j(zk9dop)06kP7lJ?n<AOnKUrg_u*GhPUTR=mJ76rC$1Yq-N)$KM5kv>mbyCEtaBZ#MN3-Gr9_{%4O6Tr^tNA9fl<2vomwK7Iu7p4g^4xWzo>133arke^RCPi3C`p1gp8sOZ5Haf`rGGM%uWb0TG3(bub)A0F}hN}<?49)PKslP*V?APDCd1me8LyIe*N-_R`y+4c+}2`706S@^SBpSfcO4%h-rCQ@51GuLix2sf~qaY995}+<QI*}tw*7({Os|nX*$8AV)xe<JLmo=kNKz%sA=vkO0amf>VAn^fAhfl>9pJvxeLJh+h44oNTu+5DQ`g33RmGVrRviUY2P9$q56sdUu&Fe2@NN#6A7+tVj8f;QZaiR_nN2y4f<aFL4%Vj=D~&eLp=9(nh?C_(4<AA?SL8NJ+(^n`+CD5<!Gia;~$fF`0uHWR&AMuE2D`A_1P_2m;Z}wr)YIsms*$|$W5Sb{*vklfxL6Z3{?KsA;6fx^wRjg>Kv!TQ0Z)eiB@lW=NdLxsk%lD{@$x@b!c^rYIZ+>{xE7|QGrk)Vxx-rqZ+g!gD{EHM6gz43yj!DXAl(z=#WCUHC(b<P1p5Sizz$<a+OM~;YVaM`%}hV*JcSaMoGKWj#8LwWlQC~T&tFBKU8G~qtJHxDXgW?WmqE~{LT)!YxAmm`v3HHZ#$M`*L8;9rLQBcI3IZF7a?e=1rVT3fuJA*2H)NB{cBfurEK4tFf4$q?#kRdVy!vH@lIFODUcru{5!FarDlg>d$gc8boiDf=jky7uuyCDrBe@S5$H!^F>j2I+VOprtvP~N;4VjK+boOiOnUGhZD;MK%OHzkD5)8)2xxLyW79TQ8(Q)WToK@ZG_j?_`ML@RcDE$LE-?=gev~!BwRH`kN8s6*6Rg*@E8x}T7gluqsm)1$M7?Q_2smQNeSgTD4$lBB(gb8tf*s%Tg$MLkQ+&~m%n7BM2p4c#Nop4TDsAB$qw{uELh9C+@7L9{X?GD3zGS4_KMe{%+bagkLkV*3AE;MKIo6s}s9P0!Nq;VA!1L7Q`jlHj(&z}NWg6E}*bQ+l6kko!`3dXkL9O|GL{5E?AV1l9W*g%9+i^7zE?{m}DEm@^(I7%&BNcG6G!gGU4AS@~iO7>B$`?Nm-66X~OSE9Mq(30AJKebxf?<g)rRGbZaVzVRv_?|<o%8wwZyj|#3P+<-Ex<RrI+3ZmDtHRgsnhiFEs@4<nGceS1rS*gO_jn=fV^MXuJ(#9&3+w}+S6f|YUr;~*SrPy^CO^Qe~5;a)V*5~Z5dbNyKY;h`z$O2UzIZ-jx=59Uu2khLe>t4M6fe#=gFU0v__sBUtf`4bTnjzuDYcRTm}&9jkgiaKGcBY9;zucr*SlzFHLU86a7Z10%zjL+iMbEjv6|p;V<RufIprb4FK&Rwp?mQQFq5Sq{3dwVR5?U1U6?Nck)!$I{(Z`Osl)X_vlRb%cAt_?Yu_OX0^L=p59l%FJE;P-OU!xL~l-IRFK|N29DdfwuQ5+PwIDSjFEjkKtcPOzPloCItKRK5YMQGB_KE=wi;#-s!N;PRZ4QyMvPl2Nm?pAt=-S`l@&>q#3|lOmJ<R4iTQ~o^Rqr(^QQ4*c!hgJL69|He?k_~kXsR}XF7yv4C*t=I8eg~eO(KKpdH={4KTt95S9H&K)Gj=^HI_&TZAbP4eid(A%BsyO3)ApTA1qBD0p0JZie`b?RZwoQ&K8<Z$2#;BaziHa>RN=KoU};d;jigT9v;uI_bx()rhI<9O5K_jgPChs12UMG!YIf!bqo<t}J<JTz9zav(*0<z2BM$?~%TF>g4*&h_Y{?P34CjwNKO;yA@dk$-gIIOLm-*Vqb!S?`6rvQjh#BYQ`a%pm4CFL$~0ZXc;Cr$);Qqk*p*}zWw7`GxI%uPhS1ygA3oa`xdpLP>;7LNwz8wnkH&uDgvvCskFAQtU%S(#awKo$7}dOSP#8u^T@86pYU2O8C^i6+RHfB_x)qpiS9$NS4S-Mz$kK-at;((>I;Nyl&6*ui#fnTccyZyDZ~eA;~Z5+%RC-9Lp!^3t13;=Ts!$*EA3aLIxEFI#_*xxYzSFPxf?J9h@fyk4p5CZE@bjOyLn-TTyk}gbHI3-s9+AlCzGw%eKUIeCwyx!@oyWi<IxG_p70se-zS2dlW_0;rH<+=Bt8}M4r+X#d4rdQ=sD{#0+3U_R?NY2cV%9+ox@KwniUkF$`HYNjj95Gf7+|7Iv*Nn?$H?5GKsA!U`)bg{s41;!$Fngyp8Dpd5kGdL|cLzYpMs-@3oiKT%pLC=Wwx*o5K86WC2d1yGawL<%2?cK0Ro2a<sIKdtMJdXAq^a{EA?ZTC=sFKI4hH20k^~YJp3IUJJGhR(HzRTWlp-e1MkVN$ji{OmdtYhE#J-e4ZVN69o**F!cOW2<)Fk=M|0N`bjieq2AY49EQ>rCXFk=@%`lw<eKD09V%)8$t84$3ef+-PH(&qqSEB&zB7G?VAl>QK;}>&1e-dv7(rV9T?$Ah*}C3R<46-3icVVp@sp8)9K#&w{oQ{YVI%b_;>kz81Bd36aNzeO%4_K!J<10SA1fI(6Bi&`ZG~2ihf7f-;=5I4UYrgRx-!61byho3M%_}EGcqh6Arctk1q;lSnvpaOUz##6&OH(@&w}&qPeZA)XQ8ZVmAqi3&OzXb3K@q!gXL1})00}pa1DNzq*R?lfylG6aD2_$1vDyJrB5U&+BvnyYWhB&lyRqTKeWllTv+c2OPN7<TsTMLOZgVn!k-lq9)k=my0e(ud(;bD9e+S;X8i0fpLUF^_;1<CN<aE&uJOU6wbXC=Hh_p|8~>nJZ%AH~<5;@i56Nd!DTR$qs{>lOgmvj{gw!0}`3Hf^rMHdpacW1Lah1s9@h{z!KtGV;`j8`fzt#Z8G*2g3;!d0`L#C3eFR7?ff~XkkH}mBsmlW^#o)$buKF}flrgmQ|<OwjsrwQa#>gi*p)1O9^YlotXzDTFJ@{?4LoLh_toFm(P);GnRG!{pco711gwssqKVGH^(@N`q~o;n`nwv<@wMU+AZar$5zrVpqVY~b^$>2v1%-81Nq<TQAuRl@3vW@G&mJ785+U3jEUGSwYHWT40@_0Fs>Dt<?)P%Z3?tS}FSYnph^IuW`Vwhu_MRBL8I+iGb%Q{e2?jBB^GMdo*M_GGOq?r5)80otT(Qv2xe+Ig4n_|nDD?lLKViIM**?Kn07Ry|h$o&x0*m;}n+!{thaIAghCOIj^jvH<351shv5^*m0g-vBGfhy>nQE^ukXv=&!kP$J4lMIEOk((%f+y|`LU&(d|t_Rm6>!IVR~@9-chiqs?d<Prp{-zkSZ_siBjIH?HcLiP4a?;eD2dDlxs8>#v>&@Y*C2g4H5bmjxDVpbNqYHqw_HE6glDB=%h1#PZ9GvU?b<~;RmnmfnTEF0*Flw5lo1H~&8HD=k|j`<VO1-bBiupVq_)AkA(L^LcTCiWoTr=>b$a2<#Egl*K*rBR1-=>J&;tv{0aKw>B*^fNP>TxOTjV<)=HkW(7lBYutSXhLX4I--P5g4$M(<YDf(vIsD(sY-3uM^oM$^Xp)n$GHZ;Y6-O2s<-+w<1d-DuHLC^A1)8pjhrKm6NJxYL<6_44^FF_M~zHDuG_%jug3OB?~D<Wo&i@hmWQ?QNQ0;$+hp#PaK(?>*$`(lpQB{1G<)eNyq3mrFAM_`gC#hn>eb@cB)J<tQkNvTi9R@60M1UqGI<UBY-esU4r|}7_9OZN-jG}x%0OI>XL%X#zhtU8Y-W9Cj2ML$OZ2Ox7T%5aC}w6|tiZL=Fg~L03(h$07ayVWGS}Y&m)xb8XQ;iQr%dzA>5yu9MZ{axG~OLjzC5$ZQKb??JfcouD0M=C-!nvofS;Rgczei%=Mc~K$iYdh_3hEQiUBVt$y{l2H}{X;F%TH8vy*TcqF(jCMJ+v@lc-fInF5sJ_9kL6o2Ad;gWrFtzp3)exDBob;c6Yx4!V_~@Y|WyWOeh25KY4Oas(7OHhW_UH1^nh)LBsr%Q2yCpZbT%Ij(|c1l-;dc{LNxA_d%J^ipop_rGy-m&{&1U~vIRRXXmo7?R<jOFy<(KC!jI<AP|vSpJZei5cPIzAiES{=lBL#1?%I@?90B7TC3d9~wmbfZd0*rUtq*v3Iso7(iYFidaIwI?{$%rpb}qKJ~DgJ%{9b6dY6C#YUc4DxZ_&DlFLN0RnX%LaQ`{zu!t}MbE%zw)BzO1cOD1K8ciQQm$vj3g1ql_erDZu8?F%PU_iNgN?g7FI978t9z6$8Jj_OPdDV`KqtO^?4jJ^3p}=|wanCV3fAGfp6i2rMqruq?<(J7sroa&dTwD)GYE=j0m>Z`A>L&#q~W*=ieBQlG#MD{EiY;jX?oAB@}h|7kb5G`AMZDL7X5ucfhZm$Ll)yl3c9;aYpp{jpK@mQ*m2&ShRUTnk*<xc$_;rYz`1E{s`3aZpPBQHb3nUZO{GPIEfn>9uqc8pjjT}<kyNFWy6Pl6K3qp+y^;GeVu~cLNpMb~7YiD)C8R%Uto;N}5Sj!%olD4*qCs)PhXj(3{eH^HS+nN}OHw&_R4=@4qwP}t(_>N-^^jC93n3|%2=8?ut=lJ(OL*Tr+S&~kXLTb4b>%;NE!EnKQ)G$ozMR#VvuW8q!-pztK<WtsdB#S#CCQ&rUTtxQC}wE8Y~C%qGxMqIk(#`;y|AhM2R60V&&jOja2+1MrTDWu1biPG<EL-%A^BN)E-uVx%8a8x7{@sPkkE^pZz}hUMM!G;md|~Q-dw0|W10L{M?;k3iF|X80D;v81El}guETg}M+7vR0f(6D$k<es&Hb=lh}_sy$c@(zH6$gj3E190X&QPyzFIlhrergi2f^n2jCN4;BI!=4S=UFmXGdJi`@crCLfu|WPp9@PHU{?>?Y=Dz2TIO&WmORE6BhL8d~nt;eai2j37o3t2(4FME7OalfVtp+r^LdiQ$m%ElhYrfYWM%%iP)Q$WNZy02SrN#@tN&?a594{->%+<kb%f{tNfFP4@uF$mgNrp(kM#t!G0BlUZHH=H8q9R^yMK$e2Dp`ptd*1h}}b$E1T>HLM1sv_9wVD{_BOLiSUiydngRWmn69DhchO<`ZLP@2y)Ib7x9X^2M}{Z(cg~B@dR}!zY*#wuSJR+P7y*<6l-ThP=mi4rcolEcV!yT|B;AS!h`jaJbcE(LNO~7b>-KtBOv|y$VF@gwRg=QKl)l>Ah9%jTH_nlI(?I>F6$ESTr;?#QzGtK*oD!CLEgbK;vL`5)%1Ck@lk{C2xVk>A6?BmoJYCRH3DP&ckeF9F7On{`FxVf&PeOgNl~RXY899Z1Z{2;W9DCHY<vIj#P(r>+>akKz?Y|IPAmBMChq(U$Xk338+j-uI(L!n8{I1o)$;_hmSVHsKhC0&4+?yvAQm2WhqWWlmvsbksq7qTW@3nwtL?oVWo-97-$Ult-fO=G3dAyKe(~ZdMz=`MbEfjG5v6pw`xs@@`jde>#X6NZKP)s=7wlzrXJ5e1t$@B;^vOIl@RW>aI}t`_tF#$0CLUl9`(moODjtVbxL+9*PFvtM@*8Z_PLa8Cux(8Qx{ltGqtwy$^R(OOq@YNYNw#*lFXX;HOEE8N$x-$htyf<U?A})<Ft!?+N~Y%z`nQO^!!d2`pY^*vnE}Q4+UlNsCU$>M+yE-pT<J7@qe!woX_m>{aNDQs4(>~B6s6Et>Lt38%8mGDKjJ(h#pW7S^%MJ5J$HjHcXIEwKTy2$Z23gbst@&sRK*dgVK*!TG6QD)L6@ut+J~p?o$>?L?6fYOF<9R9wJF`|#uF#)PmlaQe`1-FTrm#imxXGvPA|Pjcl+ByhXH4$X&e*_4enB5#1?KkDlRj8D97jwDHJC?y%8{Eg~B{^%@QyWHH0t7px_)BGJ}ky5s$c#_2L2d%1-B+3B`;UqLLZwpOGlH#^!IMCeoW)F`gwzm&E1760p6e{Z<mIC%U3)Ic#go9aiZmBGB>tK{tgZ%Sc`eo5mgwZDWhk5|N1(a1F9tv4{EauG*`y-9ftBQ_{R}sAm*>o2Q<w_nkk?k7dbpjurOte%6z&E62=xMftbN7H%LlrziLcn3}_UXjR3wr*BD-z)?&wGKwx0khuSIojNMUA@#wSL}=)W@DWveHC+*_-1D>^q1CYZJR0t~sj9S0dhd_T>o`$Ouv^JfLXByR5LsmXJd>?VSN-)x*A`kXKeEAhtNiWyG>=1%`pO-3s2j>iBo`a)(r6ZY%dU*Ep7aOls@MuRqMhH$L{8(=ADTi*=gOVxZ$3-;+&Bet;Oy1tJw<#}Wwd;d?<?fOKlnaS0^m@b&?YBvr9fwCRud_N5zo!Yq9!uZQtJ7ivc0FADO-bXo0jJ;a&A7#ioE-Uz<}{{nd@k}0&_efdJ^fy$RH)~WCp5$;L-(rO~Rs5VMEyL^-ZVbWG=GgEl2r$@3FVRA<MJ$6YtI2@Wb~AdTI_AwN(GuhmmtNMVRd+Y(Mp4nZC$w^qawyr7S%zf$GhV3_royzCssO#R!+gFZ&tOhlzZfAm$2!$T*hTZIvv@^0Bt<gNc*AK?!u7g$5K47}c5W^Kqgc(O<e$jFVGD9y6*sg9={ptLh@md%OZ|+59qhtx$Ix6sDY~!-2jGXw%x{*uqC|LC4itJyqYTq}?Zag?2U<;HR_2q@Zh(gV;L)8K8_7``F5e^B|sCme#dtBqD*v+;Z6kY6pQ;Zc(bRh%|)>;*tNY7X|9}p8KD3l@sDU!;7a>ky6?6UIC~?$fssNz||R#Hj!X&=?S=i=K6N_G791J8nvMH%;gY*(uJoA6LBT%JNCODN6Qd|FFH`4;+#cTWig@Esxe`wCaphdt(AfC^RAkNZ^m6+SrvNzp#SEj#81o}p_$aprqqRZ**~6Tf0Bmj{YI|%6*Pdzh!0%@(S-=W-p)aGz%<FP$^lxk@c2_lM{iO7IrfX%%RA}CF;BwCJbv=7rmC+cD@$@n%Rh|-TWjkUer=?b6d|`sjmbW?um}R$=Xz``f&QcB`W*{|Lc;|dAE^~HB-S>v1cLIv&7-2PB%Z7%=xEqKczwL>OR#Z>xLO@cJ&nXXti!<l(z^UlriG=f2>T%TY=oi61I`%v4ClKFmHOjLSa-+c37hTGbzOV$rE~^Wv^`xVxIj{$3dF~LRMrbzHCb|)FhS8ZHb)>KduR;a8Z3A{$(fPIhjDIOrq+_8rLjpo)8b^HcbaNfDVQv4w{A=o9@}JobmH+iTi+_!i0AeGzyI9$WR_xumPYZd(0VfMyE^4-3&E$bV0sq<`M!ysg<F5M2(Xh@PevJ-;3zHwI<!qHH-^Q5A=@80bDJG`Ezff(k?n)BqI0$E;|VS!24X-})N*g?r$u{UP1lI4%SOZLqQc6bSqnjy89Ueh?Gu@4%A)r@<_t0gFaQKgs8kqDvI$ekv!6h`a@VIWuJ>jeK7zYklc&6goFd>zQgCqlIgg?X$h!xT8jZ1_wCpYWZP^e<e1n!Q-tQIKc-1TfJf8!>NSo_m9nnlaBvF^rUq~q&E$<HYkLj2H`pX~w*C=cMFlociNrl5SaDpih9Ocrjz7S8ExSl%B_(%o1xWPr%Ssm74keDm8r?Jg+;4rGnTK_oXayym`G9YukD@zi~n6O2T2>mv_a;_|SvJZ`hAbI=tQvFWC57WY}+y^VN^_}VO*>ft;ihlxJsst_(*Z)w5_UH`28rE|;WZ|d*MQL&_3}Acz<R*vd7(&S>UzO#>+|weCof5j>luzMQkF4et*OJ|POt1t|OnW3n^ZmY&m*trnb;*O}G+;AeaTK4eU&C9(jIF`XFYmvhM~8EA9uFt(vKD#iC7UHN)HK4P<MyxBd>^4me!q1al_<85F+J^{&PwJn#=fI<-o#k*@z)a&5$!mq#cA3w1_rj>_$PvY_Xs=jDCty_c9xo$nA5R3LARWBwl}0I<GXL>2`sHg!mCovxOONRYd>nbKac@;<C;&J_5Z!ZEY@_M`ZK$tXQP~^h5{L%Y*_vVQ@A#`C9Ya>pk_MW-^0x%+kFf4yE^Sj_i!D^F+CUP3QxLsVgre)th5KQDB%RJzW@Fh^<HpQFMpx80#MMj>HhKzljL3XSDfuW%%1x()DL?r$NK^~rU~(+0eA^ltzH~@6_cBD!ooG=fFiln5VCBMX5IJsX6eibPBMF^Cwc0aU+bR(fpDO2eU-Pr(0wgk!ApC6T<A;ICGU2Xc}~;0(&=lCfL=nW1r2U3#`oa;uQS*qd8+>$ls=EC+H2}_SEe!&#|-eM;0=WHJ{uPyKJ<gK$qU5k9rhmZCaYK~v5Vy6FZ8_-krY8Q3a_=AxIADk*ZjTleQ9i!?lyyE*W7PZ%@X-eVQX`Q=~e}Uxsy^)-lUSZ=m1)RbuewfhTxQz27AC#J@fYCC9O)Qi-VAtmm=5e6=h|bPP0){h=M2diCTvKxBIEu3eMUMgQyl{^qxH-d@O(j=BBG>_^I6H?`s{Bn*wiV$Ao-;0zVCmdkH2KA{M+cWSD!(QU*4Y4DN(I*T<H+KRM#Jk=aIu8OyqtCr{+6pg|H>6Hb%oSBsHb#cwNVd_>MsC5=Xh6S2xE<RluOmWC}EpoYBX8Mg7q5~;Bk{8Ps@f)V=50Dny7@OJ5ycBks4=<Qb0_b++RJM)Z~(}!Sm8Rf{LHZCvNUUT4NBjRvnIRRv{6^H|2TSgF-qmR@`(|A-FSDCJMtfwHUYZw!e3!#<7+s~&s_jmgOil$c162Czj8u$+K$2_}F;S?e}QdyABuVu%Ir&k7{SRDrWp0(DD$NhotFB2GP=LQUJ_*&9FdUW59ViNDq_fDW0H(@&k)4%g4lF$!9rZaV>g>=3@=Fqy$Y03bkM-3JpwK)q<Keb^)_eUE<#9%K<AtQB*Rj})^FQZCq1~zEz&hPxa%bV<JJ@E&u0-hD`fYTMB{ls8DTg1&)OTnItzjofa9C{A1x-^P!nMX=r8~<J*(fd*O1zJNx6+2&1u}?}YiWmM`F$|^#Qn^AwfYIhl%dE%h%RjhCb0T^ff6rc!y8X&Z^U!S{)kVMC473H{YFem*$IwN}Xf@{htwp#Y%V-X(8OpTlNb3P9an1dw9%hrL0ZlSI7Zz>gmCCoz<i7AKqyGk^^c+L@wPgnCxVITiHg5SWq~2>~%hVrehOLUvPcAq8+nH?8Ff<8X+K=*a4w1EABJ=cWzb|8I35D(bE9h={(8NXXidxt%WJd=MQgWwBMw*V~!g2h(|Fo6Ox-wB;ae)!vi7ZPJ=>_E8Z`w#+u+)y0@szA|e7UB4Ax*qHXH;iQ>Rrz1la(Oq9l(Mx2ObX99BVTsMOH0nhgTcvS9S87h5qZTA7neWK`G7YO1zuLKGJ$py8;UffN6WHV{WYjI#o(hC{DalN_p3=vuC0ZjC9s)0$6$SqH!41i%k`2@KC~{pp^{wn3FgvtP{HrRd}oipWgGwZvzH#7;JrJsSqnhaM`BZn!SEADE#{PAt<E{Dq93atxr{G$)7qx&?ip2a^fX}5;}e>)h)wK=H*VQBje8ZQNs>#V75@#%WlCLzCdK(`>%T+O$0(ZC#oCM;}YClvnUY@=cq67?!7&zRx8|<!EJk>cX4o-bL{4Th9{XWU8roirEZZPh$9sFy_OD@y0)FOfSUKw&v!{%EG>>;tI~#RjAl@`_a}$35@GMj4@H|ZF(I31_be>FK57*g?R(lB`Bjf}5cXsD`!o9bL~sf)n@Uxgi$9c>ApFC7e2fGzn}ld8NhMxTW{pKIoS=sd;Jl6IY59a_r(C~D87o%%&Le29_>2*6@Q#sHsxGmsTk@SNeZvh_d;d2bE6E@qI+W^B9};2Kw4@CE9b0j=%*XF*fmf?>MlXbN;;BS@(-=IPQ68y5lzo-nHp!pOVX3O%B+?vo1qV@a7yqdzb>A8imQT5%5?}4>%RJuCX@tbq3`N**br)h;^_AATRg1}%Lekdo6pvWmfIVPs_UOdde^a^`P`Z{-1NmB)=KIS{HOf(Zi+tjf@qRy55Y|NCTNz<4E(&-5tPFC?!G)bT5J&qb2iLHs*zxRkoksBm-dYj+yIU3p*|?4c%4S?ku83~?@mh7m9ceSHiu+XAlZQFVc3j5Np)YbG=_nBADY{xofETb7sd?Ct*a0Dh?_J=cxId}9YxeMSL<>WVuad5vDfT#K`(v=@Ukz#x%2YW^&0gwK31R|iA0aQp%h%TQ!#@3>QqBfJnWb=KQcUO3leAYg#-4zwnxM~zn0A!c<{C-GWQ$iI74rLippl_!HUuo+BVR}&3+XTa&p}-hx98Hq?d%y6$|zWS8D#=~uf+V~|5MYe`*2-L;nFdT!9-gXc>8c3aE3T|r)oO-d>514m4DxOEnbTI1rA^<blYAngys^Ll^EG;mmmKGcL@6K7V+5#8Mr?&_9;Ki?>0gL1FlxCcOC&Q?~x@TDYa$I+O$MsgB!NkXI$dma2{$+a{AO@WKfvbcZ`rh!+gGF+Q#t<cSCAW^!jh&=1Y^}8j1E^A{N-&=xQVqKqGg@@_v@dmc?u@vqzHmQb!8vO>YbPW5XH9!P9+2mJ?HA9cb;A9zT&7=s~c}Qmgw2@u`SPjNwtXGTp^Bc#<?S#%jkkv0H;0A}_lMd$vWy>{pfV@lk#bFAD<{{i|69#Y^6}cWzT@KHb?c8-xh!`7_e2V0*HVSPwuNM0dE17zCO?s0~E9AqSuJtr3x0->l?lt0A3dtp}|RKUZ;Orsx)Gs5@aD!n5YfkNL@eL-y<)I!jN98m6r%nJ5nEKC0FeLrd;jYVuMGcLCpG;e9D2WacF48>Z&^%io(|C1loXNk1V@x^8rMdeZk%Fv36p?LD0V#hu!l-s!$Bsn03mwY5W$Jue0Kl@XiS%*^!+3mo0BaoMKol)yg~!>P@%l)vQ@X;3P}mH&fm3hL<nqhVxaGiaMRq`j{m|6zN4Dy$=W!|d3vJrc+TKfzIOo4xv3M%OQ1dl;0_w?^L_wE9v!R!*B#YmnJPr-SOALKKg}orR!u-4i<q62)~5?8J+aZ&$VPQ79kL!|<cv<dS4k2-Y$A<umg3(thoQ8<d}buggnNqV^Y~C57gZ#%BB}ngFe^nij)LpI{1_0#yF{ihL`&!-$bc%GP;5z#)c`Hyt5X&9^&w-CJ_z)agMKYZ_)kx=jryRfdLpIg_4oOd`0SmEjsmxo*mPs#ru?illnR<7u2wpZXg3kEFq>_5xO<i=LHb&Q<cdlpg^Hj*O?ETr+{EnYH-pr;(>;p`{cYKg~KW-(&;#r`O9E%M1_>wOzxRN>p_boatPfhh$r@i`Wp1cR!T$4!Xs}Z&Pd<=;KWNjVE|d8xyJz-Bjs^;$DSCA7>?+$1-9IN()Azj4c-B5#wT--TIN}RSZ2#y{=Q;uiVtKQJ5gamGl0<<pQN+cPd21?u>VmDnio7Rw6kg{?83!Joq4>_n)EnIHn>I&dwxc%#n42R5~5yNvAn4$y%};!`Pnu2hY$54W|OHpMiMN2dd|Z?KxI|eD1=->W1TvxX{l~=AwnE497&29ws=*IM+}1p8UpQylN@qu=sUEmipManRb^XQL^RDwRkV1{_D#$cBHF#|K=$kF|1#a=Cl3&5ah^&WIR`~N2Qo6x5W;*P~6UI>0Y*M6P|EqoSB5g)i60ahtl`cOip`e|DvDJQa*`jda^~QOR^oSy~n!vA|!^apTDZk;SJXfhX4FkTbjzG6*L1n$e1j*xQ6~J8X)sce-*%!wwAH|9w|_+<vk7bd!2pjY4W_029z^*rF`vR=C(aez0Xmx9(h4a*NAGd?79EZ=@R3I6vu|=@$WuE+^M)a6Wpvvuwa3}a_xgE+y|ZunHcj_xg8zqUIQ7QGP@!E=)JF}k{I93mO7oOlex5iU$Qk4HcuqQjaa{<c%6JB!xZ53H;v`Z|Dkx3?shKz)!N?DT+YS)QO_cf47=;6-X^nw>nAVpGXM=l%SJk2<o^CM@5>b4y215egI7r@2_OZmxUe4drz1^{g>(uW=F!w&R_nZvux9Ua1;}&EMFsR!%YtblNj?*AI-Io_(<H$R^m}9;|495Swoe?wkr?EQ;nR;O*jAKG9;CCMAA*Z5(3>%jl1k|SOM!V}=Xn|{mtGJca186egB50VPinTgDR+?Dz-|E-76c(=K)r8GJWHA@_T00QT%C?42Lzrz)ipuoyL6&)uH5jhKKr&d7SV=veC+h0Fuy=)2|kLJo}gXTr(@vQs<!k0tr<Iv3O)ge4cw;)2os<Hu+i4}1<KG9$0xi5pv&-~2*G<Bv#3+j1Y+2MDf1`Tchz*gHdL4B;hacQzZP@`JPp?^qR5{;=V4+;G5Vs(M^5(HJn<lFR>4va3eH{2vz+T6HUWM-lWh5B*7EQuPlWm*J>~-D=3pipJn?v8BPDBKJZ6PA2!H!Q?>n~g{WXt~FL&0<Uc_kSl<xnaqtw&p^x;scPY5DlGN!7)(OHU$@rVswOYWp0d`8l{&q3H^4P5s*{K0pTV0*5jV+1$24mx{wHMWU?rob~<26Q1+h`Z*xN&wgU&_ur*;nw*?tNs4<1?MO#if1P@7|F@A$tywC_T%*Y4RABT8{o9%#6Mk?vjC+qAGs=rwxvS9&Jm+Mu1FRpyY>fCg?xK$6%mrH0%a;&dWValm)YP(b!`^(@>D`Piz9lcnzOl>9sx*seg_oZ8<5TDPR9R!SSSb!zVGbOWw<6T1I-X{%7lC-j)>-3=emIi^{<oO5iZlCRt*|u5VZ?3E}tAcjN%yU^dxu16<$vmV|B9GIui_iS^3GJWHPKJ--D8sY-&<jz5^fcRBlGK;|djpFs6V}^-$kZY??#)tl%$^+&HuLYEY50Ut9G_bzciw9B$tgZ*vr=@2)P4qQ61L)|`~CP78RoulSkA-^CVW?!!FPQbpW`J7dl0?>Z`suWw{8K*cnB=Y|4(buc2=E0(KS{_gL}OzRTovHaGM5pC-uV*!9J+-Lkh`ZJO&Z!#?2Cs)FvkX6zp@iU9fQY3`q?=E9y%U80r3chn*l+j9qs!NUFHJn!}nG0-0#UdmlP{HM@BTP~IXnQ$JNT(IOhR^pA;3oVbsKcY=Z7p&8@TC_$=Mgts&iS8-sz}@+?*S_KH41YY@Zx{&vH%DXfHGxJH{5#i5PL_#y319<19d~$P9f4QJ94-uT${{Q0Hah|y~m<;D1a9lFJ%Zt=XK8+@SSa*oA>!F@3nSTmH-V_SI3R2V)7xvU#d|Z_m7m89H>%9x~Q$78m6za7ge?pZ`33O`pJf!wfa+@{5}iV9@jGh%<l_zT~(O-CaeFEQ6x{L{yfYDx8pwA-H&|w+xX$xPMq?e%;>#bg?TBdb^hLZaE&rI$|;6UOZF3w#%zGi%iO+HA*xj>FbLXlM?;e>I1H(Yw(M&zz7dloG&(Zl{81S26Ltsv_z7qe^Z5-GTSpAQ@8DJMUsk|FAQIQR^3=*|`anZp7*xV5Io)Jp-045IKs?{#p1*JeJ~ro^u%@$eA>ys7Fhy9B4s6+$FC0>t=mT@}hFh%CITfAr8{$}D?$7Yx{xgjCj@>_FZM?NxnUu33U3BWy_otomD#v#GCdFoN_DsTTGfc8xshtJJx^xg%87b~;oc`?QlyxU{U4i9%ro}uKI^Ye@?8?qMk`=|}OY>4O0E-CBRF1%NR0ow-gtJdgYD8@`PRKoF%D#8xA}cO}*eCX|$6=VmxuF(m4&U?Yb(>%#&5{Lhlqx5s17aj~ri~kDSMam{Cc~Xj?QHgUk1XlTRXRBdoFi>2I~Nh*XCebmUs&3xeX0W^`uGXZoO6hug+4(WdpatfYZT+=^X%)>t8I>9--@0iV}GA+o>J;1x_4f?wJ#_8o%DHuMUJU`^n$`<<`JfMb1X}MhzYTh@1L{^(c3PtBYVf-T$+b~0c0wmvAuECZd-dStS_ews28m(!@SJ<bx2!BpYby^-Fnu}kvW|=RuBmAd`~nsTF%Jqraga}UD&Uh6TA`2=)M*K*%?XYjLo)5Q#J6_)^pddaEu;_cG*B_RZyd!n9Kl)@jhWo-uju%$<4J%QmhX(M3$nQ)AcE})9-+N7Vh|dnrJRJZl1PdG(hSLDunN<*I_7r)3dW;3me)Y0K_6{C^ZH=&$l@8ul~NZ9+K^ow2gH|kNH_Cv=){x;+JQS-~(KRhIn|+IAbakn{zeqG+|W(r*Dn(Tbuh(ICkTY?#UU=JX*Pwiw7j?n)q2wgft*{6x##yeMiljfgRFku64-esM5T`Z7sPlp<78yol0kZC{jyWbeHM-4DMc(!k7)}kKaTA3Y$KTOy`=dDQAwsYe=8Ol{lge3m=6RQQZpCERm7CcKJW#PIXh<okQ<s^E524!>l(vG=vTQ)k}c>`w6U>l;)C0m!i6LgCRevR)CLhWkYwS!xme+C8p0No_wJmU<&k430JfADgky$O(lK9bl|1G5*>0~DBH0jRZ<;+a}cGDz7lEeeft8P%2db0T09+>_xB`e*x6Z2kX67p;^UWuj0q42`2HLt6>Z^XQM6JfJHFR!4#bjy<PseE+1qIFH2A-Rkma9GRwx8KDUOiE^L=BT@CNgH;3_}lkoN2&!>ynZ3*1bl>NBWaX!$7hhMvOWe9tvMc$V|u229-bXhO>o{6hEY$VwY9=Q^@<vX(*v8*$&qWUsc^8+WCjJ?n8tXmM?9{Z#P=hQ_wyA41Jif=)`;p#2iACr7x@=%q-w@nf4yYYCc<@f-<?L}4xspv28v1LmFcb*&c81Th+3Y#}T-E@iqy#Lg|T<}6BbV9#S)c}ntp+K6~u%V3zR3E)2Lr#Q<6r2KJntQ7{^IjammSnF9d;Pda$Ij6cHM%ca7-(!BuS+~xoE}ni;wgFXfw;zVyc{}|iAcIp^5u2A+7GV0!q*u3%qaL$+E4blz@!j@aE_Z(uxz+glyCls6^^<~(>hNc!*Z%w{$b@#8YZY<*EWgXq!Y}XUVwJqUYuv*4cw3PP*ulbvR04P*XcH(Ca#FGnlwSB<(I?!N8C<H=cfA~@J+Jz6M+Az(bG}?7H5mB^q`k-|mT$_y@wo@~Qh)D5_x!u~uF754=vGP6mB-=>kwf2dXZu+{x$e|<x%l3<>YL!O@NHWuK~CH1cSYaY0CU$;;FsL0YC<y@+@1ntIj;UO{qnaz|Mx%s?N9&lK2A9|D!Fqpub-UIyEuTY7>#+vXmq}kbV!h_9@b=#1ho3_k_L}5^Qx5D#wKo1s&G`$Mr>)^`2auVYm`J)var;%1jp|)(ogtr|MvcXUo0hPJ#^Ytl9R_pww;;zy(h9ZN>hbX5Z#x1Chlg=YN6l0AhKV6{hxpO=fA(d_}_p1<qyATiCCMu&t!D7JM!NC$%FWR`Oh!YFaP}O-~RsRfBo~X|MJJb{PjP6{o5b^+h70vfBefI`<K4|KK_kVSJ1&?4c5vDN|m51Q_pi_Pv(CrCo*4)vyn3$W^z;uJ(oMeXe}##`G5Ys|N57|{^|XD=l>$*(DhumiSqO5m%sn@FTec3@$>)nKmYj0{{}I;vR?"
UPPER_PAYLOAD_B85 = "c-n;BTaGn3b|vV!#IreIH`2^<06l?vOz0t7twIT<f&^s>RX|U^_qXT~@gJiDt!svd`#DA<xvy)j{r~><zy9|3|M~ad{_@v*d6sQmwr$z=WjmJbT(-8X%enM_TI#p{^MC%gfBxIQ{mXBE+16kFYx(W}{@1_x^L6<;_xoJFwkQ8}AJ4iS^_Tz8zx>BP{>N{BY4w}`{*QnB`~UjwFJH&<+u#53FaP1s{`%K*U+YiSvpsix+xkySeblf2zy8BtxBaRAZtJ-o9`V@g$-eqk5BAsnIQ!a{`iOS#%U3)5vDc5k_M@HazAeYSUF%kl)%WY^&-l33>f_e6ANRg{<h8Y0`}W*h{p+J0{l4m__xiMb*^m9X{JcKGchzV0yY>57>i=AO%P02dypH<Kvz^!DvwA!3){c7S<5|A$r?>i_e(sNjeLc^$Uu*sEw%0Rn?P}-w-0O91eL4DGpLMqFyw78NZM~eUpKE=p$7=QSy`M*~9onzH=M6l^od?;kc0K3X`gN?WR?)qMtN!)T*Q=i7*zaw7&f_}!U2kLg>-lU~yL)f-j?bm`?7mtp(i7D|s26iz+fg6U@+`IT^{ySOSJXVqdf(f<A6u_A)F0pX+V`zrZO_Bp+u65g->>?W{i;)S*DCgVt(DdD*_87*&bwZGJL|jd`kSX;wYt4_&C6cujXqDkwfcpt_WY=|)lQ%7zWe2Q?yc3*&eosntb_5~o_25b$4fobRo`>eG1<Sj{jPuZ0c~ym<#N^sZ4Szw?ON*4tVjLPS`TpD&Fk5FuO+PY80)&#X{cAZ)*_$!Ssk=`pT~BcXT7s~-?n{hSFbNzSNq@Vjqi0#ZU?2`M_cNY)YsJ(?DcB$RL5Q0zSV0vz36&Nm+!cacDKFuwLamzpE_H0Uhea5PU8DFw(R&}E%g|+Z?#S1C(r4nzCPje-`8PXd%yPkaX<E--_-jxyjJNPz24>fMSZ-6aX~-c_4`%+@TT6!>2+2<4@3RI`?$Rh)32u`8~1q_KM&gv$LW35K5x?JRjJ>9-NetE_IZ;$&F4jZUB&sTy$sOX!u)DNyqTAM`m{hFCMLJ+7xVRLpJoH}vaNp@(_uUFo>|-9t?Rcf%`>sT-{$sL+xltzzwQ0+_T3-G9eg{0VeVt9uKw)~K8^qXufHju_4j}M$G`mK?Y>=}e?6R6J$`N4dAcp9i&5{t&UG#AsFQS+6*}5>ZI5SkuIf>?dYIn!&BbAJ`dN#+%461_cNS&a&pP*YM(R4%J@~q=de-NzbNIAcv!&Nw)Y)ol9ph{7OMB`doV7jm-|=MKsXFS2)G^@|&-J;l^{&mTpRdl_e%Fh+w)&85eU`hv`B?8~eac90-q6}EujIX)ukEOFbJR^~wa3TFp_K7h>y~)MYi;<!_4mHk&npC2c6Y5#+EpK0pRt_VdR}$3>vYz6?MttHYg;?oTF2n2TXfZ-tCLfA^Q`ZV%R09@oL3pBy8dOaE}L1eyWad2o4nUm+w0j~z`8W~jry)SGxfh$Zr6FWIv;hF>Lo76^Bn7X)uqT$nfB<trY{!i+`7|rA0uF>O}p=BV<XFL)=jO0UIwSGL!G;;Z0+He<XxUjcwND|3-#BXb+}qxm|kc4KA0HhqISJ*cK2v?wd<VM3E&SpyKvv-7PfjxWi;xNmdUBBSO3)NuH4Pj-A=jFP(QfqcJE6qwbtEQS(;ds_sM(j)U>MF?5*BRz4>x7^)P;;{@-!!?9y6Zq;{{2P??MR=%apRsa-sHjOVH4*29)juD4t-_&V$O^g5!<^vRU2b&uDh9QA(JnJRY@i?O;xwU@1}^>_DEcD_u`T1LALbA3x|q8JYE+`Zv)cjaqX{(58|k*oiCrQS#Iy<79LzG{1FY1dtQR8DCZ^VOZICD!NED$4XN?W~8`&w7cq#H)T-yId<TU&@ix6=8YGY?m)86IZ{nuf0N)^7ggQz0Ar{KFP1tme*n1uFh<(JHJ$>zV2}O!@AG*b*pWyr{>qJwp^ZfS^hYl;$<-2H|%{F-+MMMZ9B@-)ehaqRY&sMg47GETglGX`6$bNUG<#8f^ti>8?}<MGG)?x{bhaqZE1CK%Q@EWIn#U2dE5D#dcEbQ%51f=UR&)<MKi4~?co^LW}R1g)B1V6j_a<MTVA0IQjYQ49KH?6bl0Xc`P0r#%d2pJ>p#Q_W%25WmTk9J&&@$?^;oey6%o`qdCE22oKtN=eQ6!O+VWWM`iDAX2Mb)*mis7ca)}J;gCB9j#%k5Glsm0B<7TJIw67yZdRh9(I?je<zHsxg{9*6rwbc<7%+;Tc2&n#Gtus{qzMrv36>XK%S?`$23bVMT=XMG!5`3<@Pg(!YrmTXoIu9b3IsmQKv(?$$*5hz4>HybzUw&+|{F9NKY{_)rrZf58vT0T2GAgL7!*=#wt2y#c53i*5K@eL;rV_7O((RL*;G~NezpgT0^&eJNq>fR&_;NaBb<cX3@*3q`>fhDt@Wmqt`*hQjW1D=yWGa6!C-a?~Pvs9gH!rbb1S_l);%?jwaUIAC1VngsUoR$$^{n?=um7nHs592<LZ5X8o5;H!$S>3;v@K7*jdbK4j!YhWa(0tXn9Sx6mgT3*H=WR*cJha1mQ~sJ`n=7X&2N?YER#_|Mg7`(B`K;mS?}y*TI!_MLm!*ayF#q>$$kEay53>R+o8YR-rF&}4d=_QOjmC{pwre(YpO`Oxf|W1*BweMQ@LJQ&^jlzQ}vORimLZ)DOda&O1|T+cZBlx<8M#*b_Ji7^3#&MF57elUt9B9g($ybp?Z0BZt7LIYu^hiw{a$C`Xes>h#x<~tdB_K!%=^@u|JLcuLkhbK)kNa=UMuE>z|LhFynP%dBZXh+jmO;C0lH@HDwQLrQH7GXw<HE=cGcMdaA9WLn(BfxeA-grqu1M_jA<;wIr#$PuZI?%vYrYWv=Ckb#WefU#+GL^(Hy2ovqwqQAemaQ?TW8kEJ}R+)L8@u;`CWzSh*-^Ii{8E4~#S_B$Ev>Q>Yu%iGu5_d3;AcL(aG*ITH!Q7atb?X;Z6b=IZrV%H|Vt*c&HwP>d^GIdfnS!TVadXaa`Tivrug=6zkY<At1I?}!NYjgU`2$jvLNTPO1u246#g5+`%Wv^<tg&*ae>$l1z*CuQ!a@9K&bd|-b_g81Ll4*s8O1F3U6|d#<x2M-j>g-m1`{v@`!uYHH{7T{Hy+zZKQbCE?SM_LKXZc1Mxu@!7Gio_Dpk8A6$49!&4ej;%QyQu7?mly`3s^5hjj^m&8NLdO9nAB-^0nn&%W>7Gi<;DnMG^H`j(hE%b6q}WSCFYIdfk0FVoSH%9d1cC<n8sv6~R=<Rbgw{zA}T?k#fLv`sUqwuT4duezR`OmNLjvYY+=v55IXbKxN+QxR&>1XV*GTmkg+OxLz!yQ#p>kteeIc)lQeO5gpcvD)%6)tS9%P>OWQ@Tn3{n*_O{y#;Z-OAC%!!b=ZZ_wc1MvR!3%4>8gnPyo6HqE$Ul!M@LEIb+P7?_};i_Z3k0u*6;7`lAyNCl|oi6(OD2rFqK|m{i0gVI<E8)ds?TeqC$4(l24QwUcD-1Gj+APU3CEVR4D7pU*7q4ayWG~DlXk?N%hR-SdJ`MJW)}Us!pX~<<ZItDl;Ymc-xKXn$5>@+PQgowQY6nY<|62E>tn4-gEO(>n$}Uq1vN*`-c}%o};3LMSfR5x}<(}pXy`kQub9{s}Am!DwS$Smm-ykeo_;tn6bX7PIR63mIgx^0&l47b9qiH7IdYomtgN@8Q+FvzIW5n{9*g%^?h+bBCE2iz1|nQt_mpNEt|TP+b@Hqa#=fQ-HbrxJ+)vbM_Elea67P@_@Oe3C$)gC`dU|-EfbtviPc-ZvNg9RUQF6D8U5Kv&L-uDYd4?GdGn^lm5n&--QP}{tFi3mQd!VjRC9@XDh;rbqbt^Wn%cyh={<zLS1KR%7o1dG^!m`g)G_U4u8-u=i}zcfP<Bkx^73f2{eK(Fw>_C|-1|h%8}?q)#?n><*PMj%Bm$zku=NZ(yXxZBkLqkzx>WI2tCiH%Oq$!6ow8SFot84=Wv89h+Gp=i1>@pm#gyCVUA;Z_<liP|FdNLtr2KH{=2JQE+`Ptm-J8_5zOGDxw#p)CD>qRK6oz)$Lm69HVi{ctKU=wprNkNnr$yhQu4YAVS2C6<Dw%!w?C{=RVK$pT*_G+$O{epRZTw-0l6Fp|9HN*=VykCUVQ8)GXm>doRsA}rl977Y`dlr7M<ThZ`@bTuca-vW=x?X@_6f7ae3_K#*3F0Wy>HW+9>%dgu=ZWUBqzMW@u!Z}emqX+Q9rMHR{o_vC<UcI1ImxU>m8uHo%q|wy*<FEh5WQ2uS@nme(#-muOaD5SzKj}ddZcE{IRTFPq-(3`i_nN3?M&3tdAJv!#{txu3s$sFJ|x4Dtz3Q&r|gIwm%;-iAn{ltsGq0{@V1>R;#_J6kqCHAMoT@JbEmZ%^h`GE-jN=N2vbup7Q*4atLC<`W@D#u7%cQ(n0rdv&y<-^`>-r+gj07y#+<V`n~0@)F@eXovoI{xeQxbmU;ne$^rE`GR-pL<#p1`tbnB{pw_z5lc=;#-Kh>rCCX)&>J8KzuTajaYp*xe*>g0AU(2blsu!~DdMfqmr4Y)Qx0;adnjfr9?@o8O-numXYL#R=^IHn@mDg9CAi=GW;;_cOoNMhHC$z3vRQ<`R5>T$^OkJ?Mu1$tqu1E)MRqm=ElvAk-mfO%Y9&6EeouzuziorctJJr+cY}CK1t8PJhl;y`(mBmWgM;ZQeo8HT+>#o$Q7+uS#h*j6&sqd+GS5CD~Ncp*n|MHA=;|_OjuLseL;_&M)7i&=`QSGZe@-?-D`W#N8zV3>@Eh|-Dap*2<<(65~m#uSqs}pU$wKC(Y?Dlyi?^Abhfa^w{&dinyd%2VQD5JQ@(yzxozthZqoxpj+rj?a#xVe43W*yxxaZF`4qTad|jlJIE3F?vSbk)l0j?}9tqg2kV9!FzW3%Lm%G;Zn(bv!F8s5gJCyIg3wwsf;MO>%#}_;c;wGQ>P*MO9^z%8QjHT`RUqbFdC>8QF@l6eE|Lg{`A>jh^7^dcDu$yl2zO>IqljQr*5Xf6pic)!rN`w9ZP!1Ijt|Qp*k0LXuHdh+F9o!+DCWl2z3v!6;Oww3hK_Fe`6law`UHN-$5op)#r!jnp%%sns=6Ci8nwikvCyJ&8yvRCOMJ1oVQeb+R4ri#8p|Y1`(-Rj7AEMQl(M=QHfTH^%zcojg(`sHdt+!JqDBrxm1l{rc02I2A4H9n~7nqh4&SuPc?S{-4?#wPr{7^xn#DU2$S%d{cxwdTQHFMuk}weOJbC_~P8!$vV!qWV&<n$(;A^hc%WxC~HyMT498)gPLk>U0@|;Gz1g%Iv+1sxF>#QW%}b=#ra}<=b%EYI_sBosp4e0Z*%ybfE47y6-m{huI1J>v7owoT0t!Z%a`$=?Br}vrfWAJ&UydlwSColK7><sLHt!5OF8bkD`i>g{qN;5>ulBbXcVkZQmwjmBB+WpDx|1=UFu^w??fpuVY|%h(9(Wfo9-mmg&!5@muq|ZfVZif%*k};=2Q9Juz69Nnw&m{{>C|?v^ppi0&7I~I;RpCHSuytVrj*Iti2+=Q<>*tq3WGh{8-N;OHeXZE2;NVFS%Y(R{L_?lZ%^N!DKFHoASf8o6qDA`!=ue>(Fo3q_~vkYnK46JZ;&ev(|mPH?`pU08X|-aR`~U+;Lf~Q~^Zsib55Zx9<dP3QlG}{)5AtyuxHUf3Ph--Mr~|{;-epDl7OE0$p+}`4a#{tw=5FuAHwWJ=pZDYwIN#38HsVa?{)pS-pa=SFrMS>2I(1_6(EVe3_Kjt(%VKyl?LXJ^C)SH5KA-nh$lHFK(o+>!HoCOJ(az574Jne}9cCU%}TqLU}v!x1*cfz^@ka(}cV(+3Wbdcja>p$yB7x<q2!I?lsG*gij0VO6C5S@c1Ky{0Oo>f{+g{{o%lVwe7!}zE9Ked1pS)(dS$LeAr|x&jzkpds*-L9IX{~=##_md|u<3>-laa>`jgHR+_$KPn!1M+Yz*<@@E|mxL&!M(tvvQDi=MRj@sk%R0XZWv8nM(`fr5<7gUe*&=V|kqP)PH*6FUhJWx-nXLS{N#Vhv!&6V|eT)2wB>%uS2<L24wfIr7kuWn~m>n*!a?^QT*N)LBiRc`9l-6DFJyV^HM5iLAL&GHCRx;(~FVT8U@eTd43I>N3`SxHcRwtP-B$RSngs})-(4&)E44lHH3_}1YE>nL1K-Y_#2kH~T@#X&svg1hE#{hh9I<?+da>o?qp+C&IU5ljU+Wh;ikoc3l~l=@Sdt~$YcU9NSjPj0c~XW*Lbpr)iE!X^Va>J(MDP{}mM$a@S^Sx-^s^3t15y`WzBUO7NL7b8+jDC^oeCb99Rw#Jv%Co8tK@>Rm2I;|Cp@U|=obkkNoeI4*Me&*^bQCmV*_&Y7dGHZ3@;~n1TZrZT-;_4Wbw?FDp6q`<nqDO!CIe>HPRn>Rqrml&0U~Sy{hp86~tI?#yR<FNaqc1xjfiFz$owKy1YLvoO(+WNl6jaVw&Y|4MCGa{$4U1-8nZHAU;!wj<^{fXyHNnpon|cDVRD}H<0laS2>om?=H?3|1l#>Iv4qIw+3P8bF)o}ouS~%QG%y0{8&Sa`5zpD-cP*YZww}+Hf+k#&fa%p)q$m!Zbm6tl7`j)E-TU%T|pn#R%6t2~3>*cioI#$&#IG6aXM0anKF<rI!SWY`PuWkFiPODuG@EqWNgOxl1$yYd<qt0;$pK!YB-HyiPb%2u8#*J3@#aWfz7JMFDdhK0ZySiUDY&o}EkwKYr_!K)D0FjcWXSpGK+!V+qI0gXKmr<N;$$atVv-!jBO$$`QuD5<9jKHh_p;M}=czP2$U-}-kKM(ADJt+JQXI)N5O;@zH!<~7XcNt~X%uQuiF)g8Wne&!tBq?Eq$K`{c0RCU5{s;Rw*^>FX{d6SfU3)DHHK75~*XL+7dk<Sn=b~Z*MZL0%p86Uu>P#mq7<}I3IpY*u*xKhnDtGOr)*a;)AY!RQTvnx}cQiY(x8Z-=$hQ%B-?H~HeDBk=9(S=~n%ez(jAS<&538)L4xvij9jKphNwA^&bNZ&rjp{+V=N9N}ZP6=e@M{$;u1S;YUnvuBqx3v`=-I7JE?~BjvmyE6u1)80+P8U;^{60EO}<lZQ=5Yy*|e_Mn7W0`qy8KwL<O}0J2RatLw#TMD4L!+I%R?ertuYn%#M3@a+4o;Tgo3S$$a1Dllj9g{;<O9NWup<lT}uLR2!n{03nth!>;EELR+EZCV+a9C6vw5BK#%FdIcqK@BQ{~Zx8S`k8cz5x@hx}eDBtKDfQXDp<YJdf(a;U2W|l{ip9c4mIZ;4yf~dd!^U3&tXCBBcGGW1_O|k$w(!$jye`%2xV^XH_4M))z_0QkTiHyzYe8jSS4T{<PxSj|fcOzWeS{Yu-uJ^V{bIcTG;W`_|KnPGoR`lR{P}d>3CKD+K^l<XEt6Un?oj!Fv(l701S)iOnJTV>UBBwj<$d**0L0-9yM5XN(SJ_Ru`;Q$p&X*R@G6vQolu_u1~;HaB?4FYLc3o%0cXM0Dp?1(T-DId+P`{$+Fe8fUCm7i$gPC=Yf0+FKDZSJ_?xh%Hnf5d8Rw!_QL%SVMDt$Bh7FbAq>{Nj$qgp6)-@@MT}S1DTd!Z$UK?~t+#k4F9YeIh+htrWS=a}%1`=F`&&}kNFa1rC?<KRnV@E1ktSeQk4HBt7q84+h7%{JvA9NL<TB`#pN-w8zN}zkaus|>_7IaJL9C)~nK%I58szFuy*q>=pT6Hq{ievf!GiuMRv0-IO)EesrJ}Q!`nYxP={iFm{*0N3%8pGPbplh4!7;8SmY1X!tT@e}}aEXF6Ead$44`mGw$j#U*HQ(DcfIRlNSQQO1Xor^%n6!=Nt-fYiHf*zf$DujLt@=20^FF=S^d&1_pL}0^FYFd?al=v^73yuN%$<tyb&i-f6`eX{tL+xkChh?HuGaujSvd?FRbhjG=C->{1+b5rTy1IvL8+?O=asvyy!T-&mb!c@*orUfllEUqT$L0tKv#KISma6#>sACI@xD*5BlzB~X=UXja{&&R&iaV7b;>Y5Dm!JX+X@fb)U2DXF--p&bS(=h(62mpz3U!oI5Qq)&Us07-8x|)HCp5Y00xC#e*kzM*s7Dess=R_z%~7g3R6P;JVoG$k?z9w4PJYhi}wwCpT=q5=EXfuB6=q%!$^F<zZL2)Pk-Q8v8;hcu+&%J@?|(HKu~5Mc;Wg%j8;9yt}3K4phzz=t~*;US5yX?3r=yWt2s4KdEqkIM{Un~1y*(o5^Il>Q@+jNWJ0F<Hl55Lc5hyxi*l*dDs@3zlu^2XWcasw)vEh-rqr9yp6=VWKwKeF)Wg*~Px^z?b0mJNqrRnT3x@@bva(ZkAek0De9>-7{LdOh%3!Nc)_yXPvpxCY=FP`*-okl>6$$9Z)aBR$iB$N!>%rwYVSj+Sl+7wj<LE$;S#?WCsrJcje>8o|{?rH8=W9Nk!J2zo5A9`(s5fx!Z|uvbLz{fSWH2Yg^1gfX>3r|qys%B@O^U0xgn^-rU}<n1(17rt%PvT)GxC7Ss!wH$11%{JBXSgPbX*B6*rNfARcx*KB%2EL=H;;`A2&IK*>FzA<%jz>ozEZkZeF2!ZN1wL?)4~N?|I)h_98Se@Z6r-&b_83ckxUJ7Ugp5uAgEf0EF^CU|d7`V2(;AM?QJI**pATL4PnZKV8G=jQ+Hd^D=YU>M~Xs2tkRdj%Bcd`P2*3st{!B(kamksrClcgf%uQp1%fP?^xyS*Wcdn?H*?H`LZta&3m8CY2)4tDlb^M`_7AOXo+bdDsip&Gxg%uU1q4WH#9ST4Jcp1*E>#md-J!ud%J_TvHUb6?`!rtfz!tPx{CBlfF$cH${WU$d@rnd_(&T39vpuJksra<M?CW3tv_Aar=kBafS=~!^WuD-rq5UZ`Mk+iE^-S_ZW;cOt$gW%wb%w2FZoGje-fTeV&?wTE79r^F?zhp#_H7VyPT=skYMl%PE`I>YhKf2e#kHokI++GlrfHqN)!bueeO7qKChEV2tbxFL1=_^eYb?bwK?cvEp$ob!W|_Dnx(!Nlvr^^>uDF5N-eK2@hTSOAL?)?{+pL`IUK7t>Epe8LG7V<og5^%d!6>$ntFQ=<2mqKGWk093Xw?66+YCZtBdPRhwhEaGqUwEsG5gmA?{q2imu|L%FC)2oyuD+P~^UcFwxxSy_^)Z{gdZxlIq%cOd^O{<~pXNyWVB@<VvT*T9M8m+<b1*w5qSbeRyt7)D1LSy~RyQ$C8P7bmw#~!+%u1TEp#)rPH3J`=D-cjd1?fiK&oDE)leEz1JqhxFcl&+;tNz5P`42jY}J`DMKQeQamj~a>1T$-{7MYG6{c6hjC%Z_moVAz|i~bO`G*v*D(x){^F)eyFdn=yB@li2c$)LMSkZ*HgFm6{qPx7q1Un2T2-B+D-tiOxZHuN7o)k_YwZvhTg(KA?4?v2as-k;)W)X39RB{QBsMCP=Y9=V$zI2?mYORn9~m&V=~lgu;k0Sf;_9d6xo@UO`TU9x!|7AnlH^Ik86_Bu71Z>BdhY&}0)4%9TaU#FR)&q&D%y}0?ubt4j1S1O;whG<3KL_#aLI|$tl$|fZVbl?&z>#(?R2(8W8XlDm&tfvvFSk08#k}5PNW_L=@<eq*dz7s*~F`ScpVBU5pSg6dnmeb;Sb8gt@V6t>4Phd?V}>wR3Sx&n-uGDE<qRI=x~2m%%Oywp!mw6<q^`kQ~D&z^9-Ss$s|rD<aObuQ#tM1yfhJw#e}$>NU{eE!c<%XqDF1z39!1?BDB_^AXb2cz<VnUU^1BHT7`Y9qov$co@MlNl=D}m#)a?RY~d4Kq?d`GP2x``WV&h7X`J_KS`{s$ItTrP5@L*3VnU|?Er3veiq|V?@`D5ImAucoB>?3m>W@xsii*NuErPr6n|r;Xw^YU<cze68$;iJ=;@fb%@7C+=y*KE!6nqSYDyQ;l-_WM|wpF(*Crb^>2@xjjH%Lk!;Rd`vEd$lqoj8tcXHTa>NME7d$*`yt3`hF*$dmt?to>vZe=;1?-I~wfv|sZQzf|XFKZ!Jlt`_=M{i_~6Vn|FfKL7RrBuVsn)g9coV4gQHPj7uch;Ix*vscV9dFaWX&1Qc#jXxNV>6*<)@`p|QVTqN>35&$#b?L+qT@+bAuKy3fBLctDIt4$vF5u@o5`k-3Fox+fu6oBHZ-@Q%YHz#$Hj6L&@o~?7IFzp)n^sd_aTC^3&jB1&5QLeacE<LBlDR2&Akqny{tOg9;;DD!@pjK|2llq_pQi9vlkvJ)?^E~QkoN)x9ezc$kvqWk5n78ctnBWL>ehF}`%6^#5juSY7azX&!!P|}!GAS$pT^+hntUFg&zJrAn4?`n&!ZCT7FJUfz`9Nn8KiPyfe2Lo&)lPLwKbK5T^Y)n_>lvst&+uBZPzqjQjWOj<D6?6B-mieb$im;OE+EVzAO&rPuNK|W~8olk!5f)x%k6zyH4C1w+Awu00n`!q+9h#62mm0z7&pigv;D57u5k#Xm};>MJR669Y8UAMk~yjs4Gx*ZFl|$qv>dpxq5e_)VsRQP_sMcp^CuC&_Kz$$lY@ubvP<O2&Z1FajTbH8;#Pt(2T-><4C(&L~Y;G$J*BIn@LJ%DmcG0ier>XDsEu5qcK*;Vr5pTBrM9t2i?6<jC}9Rw5TwDzx@?Iu@J=D+ifMW+lLglUe^5tHaH-IjGIC>Egju+Wue@Mb__!3nSuzy9neTZG<JZz2&uYIME&zdSK`3=cr15yqQycdK=V<jV0)swI3Sp?vz0?sa?zpQw0+S&lSjVJ+_YKmb<s)W;x3Jajh;y74OaChM1%OxLmg>@%uc7_q0*@QuGx4I4Wln0EQAzJ_ZLZQBbwMCKvVuNhx8=GRhkWT(;kR*yYyhGWoXb<ToS;)<owhQ)%I5NtBWXFsRun$)p%d0_bGhu*t9TUm3lMf4a*N5Nsf1bpb#%=AxD%=H;m&0DX~n)!UjM-)N91Zx`Oi$pKuLvp;DU@f~dCFEm)n4P0cTQQXM8z8*__f2YO~pqZ3<1?WF~qN&p3=x9rSNCH%A$@9Q<4#CgZ&l>x4(&sjg<LP#nnkID9xl~W<-@H868=8(@^bW{OnI#0^%B#Bel2Ol^`iB);(uHfhbHM()>$|}L%5Qn)_r$8k*f;$42-QXy$3(jg>*H2S8*^l|AO($~NxF44Hg=1Mi#-J4!SL%ji_lS2vHxMLo>&la+#RA_auC03$=h|G;p;Uy(bcz>Lf*qt=+JA!-Z{wN^5ZI<OJ0?Cw2-vrPAzrqAwvRtplIhM(M|0l3d3_zAtK+QPJ&D1o=8BjO1-2`EoS|DGxOTl}$iCX2eRbwnvZM>hO#N}M#2C!M@&Pokmx2WW9%_`v)~J-eT-n?9zfI(1OQtLLK9$p^&8zZxh^qn?jfFrMgRm#eTJetrmW6OwFd6E9k4Rn(ZLvdFsxH)~%!vD>_<jjGwjq3k^K;}dzdZHi+GZE<ww1F<nXlb^F6WK=VTF~l=pw7W)*ZcrY^f8Y?yOJ4Ekq$18DAe#k{67)L}yjIYr-cQmvZ<~Zhplgv+tgq-0TfztNDXr`QhqKhx3O$oL6|{osmZNm1IFMleJ~306j;rM?ESDS2VpAo%n-Isb99{k9g}9o4j54+ta=M!DKJr=48Hb??d_CviEY-qELReVCK~Sqq2qg;11!Q)^&uY*hcr~BZPbfTknwM?YZCn?QQ>G*70RMUia&L_}&}yUWcS4eE2e?U}pE9ORH-ioa`R~@vmXyM_~0Ce0)0SPxtj{+&@g;r)l`OH6O?6^WA?w?sszXggbK}&yDU#8PEs0B;5QRb+N7%U>z>eP+vOSMjYxu_l~7el+hb415BT2OVhnJrltQ?CQGuk_Q;0o^aSv~!lRt<EV!D`wC59_0wBF<&aP`HR3WQelmq3#k#nZga)R8k{5M!)msRoIh$s?g{K49Woycqyzo&&9Ik@#?mwuUW$W`I=LR7<}FYi+KMUcxLCK}b9tE+%_+6W8P-D%M5jnH^V<|~rbx<?jJM~=7znH`$x;Uhx1>TYgy2g>QeS=E<_x&nZ4=C8CeddliJliH%lpXEw)hU;j`{OileYTkp`|K68rJ%qKJf2X8V(MrU%SimQJz&mu)SWrFy2XPyOPmCyiMLicrL&b7WGw}-Q{Z_Bmng*w!lrywHtU$>8J3FQ)>_9`u+pf(%m^nHTH`BfA=0Lt5b-xBvn5*K379xriRZ=>C9k_X$rd1)!QKm#17Nmx?T2@fFLaGypwgmya`@)TS5gc$YJ4l%lLO8UkgZ|waNFa6M!JTdg&iNiiUj}m(a_s6VS4$nA$cTIb-iEde;rMumRQXbltxboE*C}=b#5JTu?=hC(b*0|NaN4wKbsH}YDI``n&OJmO>IjIj`bP>|E2eRMVr}O=T2tj(Sc{;vdptj20i?bPm3}rf>mJdQJ;%*UVwQkzbopW4Yq^S9v_{%C>KiPU#yq5{<)Q%BUw!w_CzJ8MX49FRcW+*w(IAZEy*em&9<~1Cp4yY+r3`soaLN$-@`N>E3|=+y6kz2t6T~RXIl#x23AqEfASD7GbgR>Whw-@Ul}_E!1~DYO80wK|`b6?lQGMb%W~2BvB-5>%kLSFB^ZLrmrP>$alRC(?J884CO+BFPEoi9Pn7mA2WF>v?ts|iBE*QLMz3d)=jYyqweH3h|NeEsA9CdaoIvtIW=>0~0^=<7Z136ifpRV0}H0Pb0R(9}eu#WYhSBN+JnH`eK-cjE@p}@;y2=;~=1)xg3j*)D@NzrnZU-^;?i_z2D<+vR9_e>Q?0Q>f2FWW!a$+tC`?%Vq`PP_HPny|(yfIARU!8gd3wGf46Y=V8|8`9$f+j9GL-h$oJbJzr1xJrb3xA2Xz7$}*0wx}ZZV<?}$9rfF_{on>BYdIT~`NGX7@`sK4X^nSe{5o<?i}VV}K)t~_j%e%qpxXsicawV+Y((Tv15V#-Aw`6{KIYN9;*huNo_*Zp3TA8hgEjf#zD>vShYkE;b(u+0W|YPoQv9H3P@jkGxmHPIt($%;t=Eb+9vZ!aF!T{-z2lO%`+oblw-cBw<jaCg*K9tH(^gGusn<%=i;C?@bAjD>Kw-_G8FE~RA&MnuWOjcI9)FFrK7x_AyMFt#$=H7w!%uVZx>B#x_PH7FhYy?NMo0qc%>Mqq9u)GSmNNq2KSRY|LaEO<<I@d)dZ<4v_@CzO^Y;IFFMc^PpKtf`*}mns_8`n3GSDOc2sx_u&I2B>c#j|;qO*52XXUQzk<g%`KL@(ZhLl(VH}Joxic=~LI@PBL6}C(aTE0}RVBp-*A#|)kW5P>6t@6g`SMv0n;51L<?LiZc%HI%Sq-*sH`1YYN^0(=4#2>HxooO9U8(_!J=Vu!?b9W%nQiGxvuPIKKXpA<(?KdQ+n`!Z!I7F%pEwhgrx%hfSlr=iZ^(4nobgt8|d0|g(c^RL&d-3>s)VGR2&tLfdI?88M3mW9gBZIz2>rwn!M^pJ<At^b)gA=k|5raor!n#U7e*2!K^y`+)OCm~_%H$()1=E9F1!95<SV+otDZ24YxE;?n!06Eyr^T^nUc`PxdK`+kN4H`Z@Mo;Uk)|rV2svKT^{MvIsXsFah#HQIcSDH+v^n|gB0g>G;I4C@&Dz&+qFSAb@;2enO~>rDOYbFpA+$@x&>Nem0q}lB-3115d4VD7Fk%5C-_Uw+DTD910+(V5A|y%1am#eOC;%Q*=pA0*iVH(kOr=a$X?^_>RLEtZQtn_~yA7pJrQ;k*92GS2xfIeC3P@2wEI&Htw0vHm_xXEo*0iv%jxTk13U2xgQZaj>tZ+H{3z7EvJ|t3>j)4v8x2}z|OOj8{awnc8*cO?<$l~0ZvSNcaq>v5<5>kAp5)&vGYswrYiM(P^<vgG?p=m4fAHjG`*5Q4*UMF$dw0UU?D)k0{Qz{g9Tr1>t`mU&B6Z5DO3<yNX3tD{`ZfqlCCL*ADMF-dmRONxA8Sf}UEg2T0vwektd71$=IJ`lFldsw0-Jd9xurzQh;Rd~o-`jY+Z`yPwf7rNrbs6}Dc)(CnTB=io*^70%R$NmSmk|JSlCjjU>YQrmLo{_=#-3b70Zg|F1(n@Qg)nY|#AlT3h#on|W-8p7VGwNCU<SPm`(zqtLo#2v`CQJMH?J-eF=XWxu}NmnrDwuPlpsRoM=K>AfU$|SkU21q80v_Rl=BDrJa84XgG_6=2xaKq)Dmv<SE8>fbop>wlhL0{<ZMf(`!=1)Y0subZIT(rkd+A_jT$BV_2VxO2xRgk8WH{o2<{4qt3tdJFdQ46db)EJEl+gf1Y>1wdqxgqYSzmyPfl%e0h6hm&B+gUZa$Si?AyFTu>Oq#^^Qi;(iGmEL!A}Csq=SHsTdE=^e`9>JCEwe8U^dLJZ=+6w&*L1!C&#m<hv(NH+h7~X#QYVe!6<o>HKLMe^}%>MtaFxiAE8(ItTnQLO0==R8pgTyheE7SkA!3&P-296!k}x^$tzme*Eq3-VR|hm@j)W-MIN+PJ1>j2aZ#PwO@(8WpL&qq<U{ul+&zCAHc-OB>#vVU$NFZE_u7}w}X3ofKU7QG9Rxy_C9;BO?j;$*+-o#rv?myJNaW-*Wj{$$H5;F<40)q5q^Al=MUfYr(yro<b9fi*G>66L7(sY^D)Q3k~H#BzS{Rh%bn)-7Qux&-^-)8T<7ZuAq}9BI*-|q<U;sOSUdrf0QX*>E841OA9HT%qfZ}rJ;~#+>a^<aoSQ95e1xu=mdp;KW}=ihN+;KpLL3GjnT91)({<|U(zMJWC6yE<$Mqgl5iy!D0SP}!rpm+Dp;t=&Tu25T^oX<>#c58}gZSSK-J_gO9=Ju*f+RZpW&NRMIpxQdDL~6RgFSC%_mKL*R;(R7qx+yox4AGuD#BXm;ng7wMGm^6-W~P2vNgu3mB%@{x2IBq+7h{XU|3^!zWS4jZ$&YN{zBjB`|F1WpY^#ful0Np{=k(Ly9}}wVzg0X5F(;@L_=*qLKjQDPCD3R>W~SRAiB(TqyJK01DQ=S<>($Tl7!tvG-cZ;lhbeTuE;#<JFQ9h*DwuLatV18Ix@$zQLKNSQQF)i@<tg08;umZYnzbu^QgVH=)IyZ%1Ky1S2w$4OYaO)DI^0`aWkqEAe>Biwf)<{nDujw1`zWRkrFWGeQ33aps?c3W5{^mU_N@WT@_cUwd@z+ZTpihrOq|v>Zq4R7LpgapMamW@;i9LKI+7uSLl86-WxTo>T4%SuR^NB{KUy2o0WOM?Y^~2PwLNn!(*s!8yN8jxUZpAl-aw}Vt)wyV3BT7qcV^T#AE}835VTW4cg+j*}e#4j}QV<q(Y6M+iOxn8PAXmAvH2Lt*-Mqa;{GU@xEB^bNJq~d2NOc;e9<=VCOShOn0dN1EE8#LfrqLRB-!(9kKGWrD}C6CuSR0^Y1Rh+K$mDyWFqG0rR#rR_aR)1Fm~@<W++mQQ(9E-#{FC1hDFZ29V`t{@!+Dx@Oav{9)_n^_3fI=&g)l$A2sj4j!cYTOOxJJvyQXIuOzV`ZQ<o`?ng^H=(q_*(=%gz?&m;9OOL_t9{J+9y1m|3&2ZGTDx^e24wVY+uv4kHX=XVxcOwx+c&QdeSJfO-!O)wJ*i@P=J%rHq;hBI8eO2Xr$84#vLOpbgwf}LT2PZjr|+mp6$-Fc)};u{gjteA;>s}Y5AQWu{mDp9_T+u*=7ag(xOrWJCEys+#_b6+<NEfrORh0S4-8*G8C$EM9`<@>cef1fJPjH%{mjgP1Dj(B%=OfYtsq%U{&LTgSDT!`Y%eFX^261e59beiH!tyv-C&73f!RIEcl2G33<PPRKJ+mP+pJE&0Io!<EcyHmIq%S4hCpTVXKwL326?;g$<xhF;RoCKgMInw3QkA#r;VIfsjHZTUJBba32pW!FCoafiq1^u)NMmJeuC}=>$}y%6j457t#^F#_U3Q5_jV1F?R?pm>E=y`bK1CRMcUqn-b#eXqJLzlat5q(7CVR>P?HSt8|D6I{P>Ev-r>pHkH3B0+Znu!<)<NeU9|TReC^EVDh7X@_WdzfqO^VuBvRU{4f&pV`W*^?M2;UZ)<-1r;i^9z*@vC~uz;WT;q&5ro~F+?|M|EBpj98MflycJ8hJ_m<4Uq)j}lcXezKP>Ga=FGzC!*bF#OOsH;=iEVkI$v#ej%Mzom^T+yM0s8g($GNL}5Sdy;iDxM^;X)HXzi*r9fm%M-Vx=5bLV(Ra_tjA%vN0=Kvug7le$tr$)`@P^_jFVKe6mcr?`7~$tSG!1(Sv-C9O-Nq<_uRm}LX0_`t_G93>+9F4N;y__vG<#uI>;0-=W?<Wx-PbV1Qm9t-L2}6ax9=eVk)1^`wr9&8#6Ph+f!Gi^0`w%9XH4!uVSsz88fTE2nv43&q3O5i^BFHvZf;1ze{RmarZM?oWnuJMgD=*_b`GD++|}A8nt#)Le}?9?lXttbqTr<?aCJoimMM>2k>r^B>VjP7H)nxJUH!6iR0b>}P`8o0bpVzd&|=Go>Oc%4u0TRx%oTND>N6ecpJsLWw1d)}R~ku|*SULb*1W6>xKUn1yCOe8r_eCIp21ha`@R~CHX?9ckaW;{0I!keDXSO1>eAd>f?ocPh$2d9#uE!bXu$)^ttqopRH^;Z2GyNbLDDjgs=$-cc=fAT+B-{i)VC;t1WLhJzAn`36i&M}Ei0pyk<}t}ue<!D13~^qrK*y0169TP6iuRHL!_)nvYd);8q)mzLps_d7^_O+<Z2R^4egXPx*gi?fNKr>F$ozrcYxd0h$)sYRyAMZ!&F!A=R5EG)l$sY>wOBR{hAh*iHf|67rqS@@-BF_ubM6u!Qxm#EABT1On4U7K*Y0-$+yPE6DXo9O~f;xipxB|`XnW7((QC3o1r1bs%vOjtq6j&Y2^{oR?n3erzN`iG=#JDm@e6T9N+u)!}3yrGbg@B+DBRKh89Ad6W>C_sC^k4&4E9*J0w{elDA=vW6GFGhe!-*UkswU*b73Ag5-)$U*TVQ(<tslc$=iwW#Q=_d|LV+jN@!XrVBTn%z69f^)+)v@2IgHsZa0n271tjVHni~>Qn(;I4k#)lrxgj8TOM#^AcvgkuWC|*r>6Y_YvUuZCLdYUA#J+nE?9oW0T>3na9bJOjquGET>(YmxVP{Cx3;VFgq`U&>uQYXIgA6B%Tb>rZbDFpup*BWqkZ&tcg5&X;Ga<T8`$y7ATY#yvFNHUi#(MCgcC3oqSuA`QFV3bKbchR`?Y*)+XTHGyS^Wzk>X;YQ%-NyXKcr@gv}s8*O4ITvdi_z<aK#5$JG5ZsHY*Os;$KaI-I%t>zD=<%i2R9nT*&abBX~e2}WN1@0(<(QfJn&kIfWG2|VGIqKS{)ba?te|L`8-)DjS5^%l4leZIpJG-}2n9Szes!aFpeKhBNd#{OjLMoQ$md=}Q@veQ-VBM~S#XK;@yYTgY4I*Fh);lP9JMXuXd%J;`k$f4E&s+97fA5|7Ttu>y;G#%f@DbL9TuZcX4C(zN9{va$KLV?d=;Omhe|WG@^ZsG|KCQ#&wfQ_vpD+INalf;ZjQk`6ZhGQBEx-NqzyI66|L5O-`^#S|cdLK=+kgF^|LfoW>;H^@UTW`t`_I4q@9&@Jd8uE8er6!Ta#CM(s?69N<hy{)PHG4B0yhEUhH$?{fOU&<2uSc57p)4>Nj=qvMZ~CQ(34)I$<zV=5qd_@M<S|V&1_B3!TlTDu4LsSmCN1Q`u*s(i3QN34y`x($ae-pLkF1f-Z0+kdzNbuX1kG<-&LH)Jf9trXchm7BXsEvT#B~fo-Jy8Ngf9fvY{SxplnXQ1S9H_9d5)4zzgeu(%x4VcIhZ45X2j5o^?Vq0cZc#luzZcu8B0G4)apSd6&s58AVezYOz~%HFx!NgimD-(sGdy#;SDcIz)%fFkm+`Vr%o3Fuqe_K{>o5S#F$zC5I?wY+Xb(>w&s<U?vBFZw~bufdKph`5F@26;phl?8Z=9yy@zrlHJGw)h%WMP^f4j)v?GtYpO{nfx>kk4B8z|3lA%#k@84s3Q}m$A5NXki&c2zjz$ADtzDYOkty1V4=MwgFeo7?r(hNZEbKM}7%ni96)CZfNr=&^x965nq3lD0hACr_$V}M0XWrFG1cd5KQ{@G8O_%IGVpE@3Viwe|rry0r+~*E<|27XbnkZ{Dz5_*GdS+e2wH#4Yqw$HQi5CjG7n`ePK0p>dt9!z+>*jEgop~reb6b?ei3L*uA#LRCm{a2AMHU6KhKPlGQ14vN@6b^%GoCq6@u(<P_`&6lRAzkr<uR6o802|veNu=-l4SXw;FV5DGm%3SXr6)Rx=a<I*ZX7|UZdofnNO%bPqe)&kklW4NZ17IlYW>14CZ!`bwu(O?_7&oHS}z->p|*)+uq8r{mT4iaSo{t<z#5K=c3OOg=m`kd@P>ct)C&IGvy$4SsUiSY&nB)S1fO4k#1=SJj#<T^W`NMYqn~O?tvM2Eu)MxR~)O>aEu;x_LwFE@62?hoU~-Rm8x837E2oJOb7V5B7sjT#-uB2HkVyMh=_2|mEm&*Jk7YoQ-GG%!LetOiIH=0t*I#LK%JT35MXjZ!cnSJ3Qm!>Uh`VMqz8r}t{eXhXHmvs&BkrZouZg6f3`ScWw8~>c}+ql^r#;`nNlntF@6Go-!+4|kb5=?VHws;BRG;RN4`xtWy=)fFhQVLd_WdhHo(xsR49b4nWYE%2I3=6y+?uakdklwQf*tkw@f1IhCfuqM1!gVH%Y6>Ef2Iu+oMEy<jr1K<#o;VtYyU<$8(J_lNcP4=&Mt-&<Qn#jAI}Kk;CHt#CL=Flm1GK?nNDmF%5fe-*caheXJdd%1r)Qi<lIFDBGLMzOOB+H47zoD42}ea5%B6GD38Wr`>(yBmN6ZmaBjOy|JGc=nAr2>+VVi+W;p8RaMvRS;&C~2T0A1Ef({ikpAi88TxmNHgKIxKGWsglTB`c&1V*`8X&D(^<~PR&j16OieYL32+%!BhMk!eHM!w2SK0tLL62dGVWp?!+ZC2zR!%)q)|edTfuez!KnMfueIXBFu8ZQZf&?SlOsTvK*9`+1v|Y)gY=n!MNidn}_zXqXN})EPahd?>I}3Ehfy_)eFqBLi*?}t@Xc<=BdnUVsoa>Wy7V08gYyuueN6VgtMKbOjgs$K%^3aZpas<I%C{3WaC=8BiWzEmmGsvMGN62v`mPAciK!Jz+jKNKNCXSiklK%OkHT^hcCY!6>2{djcoo^Ohs62I1VQ&~%+5ifBnRW;v4^|^AIs%~;NtCG*w3<_2j^-j^D7Ms4fvSUPK&S{IH3%U*Zau_BXE@$GRs1hBIqi~*`8XHQsrw05Z;x1qZA6!ndyIJu<1*|+!3aWAPsCkaz_-qQ&{{J2yPh{w3&pyInHd>iPC2#sF?THkI0)53d1j12dTb=AGQ*n86IYHG6A{s4jWixy3O3D>a(|MQuBc=-itcrWzqz`VSsSdh4qx_#&tt1E`5L(c>X?@Z$w<svKIt(tWe%~<SCX{4X8JXK%;XclJyA)>{9vOU4ob%+i$D_^T~8Uh8zgf`WH%$~>$w-hOa17AK3P)3uC%qG&(q$8v;eocpHTbBTis6LE;bBr{L=WV0L(Pv&@pclOhHJ4q9fr<ae@q7cu=?Diw{tzf+K+yJ1campm0lOUe{y@p%_a^d8(dupnuCdMqn&em+%S^|MU=#ZAfRI`R+rLaviNLqv-|267nbUkM0~TvQ7Mw!NO>_(RdKhfVrD$CdDxGYhkMe0$OqP78kI)oyOQjg>5LlLEWBLbZElbG@1d?=rP;U0Jy}jq#xupGW4!BLf1EJ$lf!U!|61u$(tgi$D3rBYlg<i{o;g#KvDdl#(4H|EW0D=;NVsfsbY{fGB|BBG2loO8sOr|gguj}#CW77*2pzycJ5__O}JSU*ZpUqWG4S0t%{?s!G-%$A;Cdf6HjIp*Od&T9Z{u)#5BiJpS1inGw2%1$je$7T7W-79X1+9%fs}V>U-KN-J~nH7}m-ck|T`vKcHJU(#9gN5_MvQE2e=^8@-|QQ=SHtHS~b|g4`?fRo!-^rYpl}T@ZE6#OtJI554b5!nFvFJGmz^GBFH$8dM27n6zZygVYG((!5gQuHUjU#|AK*QMN8m*kq9U72ZV%dC#o`2sxACsi*Scn-LHX?#Z2wc<3+tO7|y~rHm?BlcR&4gxE=Lki4dOLXkYQHs?jc96i3w1%@Sf2Eb=G(&)+Tgaz#uYf)SXBGrLFgWZ%vw2Yd_bTo~EE!hNra?9F5J_7bp{5f+Jn}M|#4f_g)?mOX4T@}hhX6ka@K6AvBYPK*0&`;R~gJvH^Skw!(J^W|@Wre1YoewdH@S^2%pD7Z2OJ$!)@u6>rmZg!o%#VR+8qPFMuzWNsl=W&ybndRy(K5-n{^3k<ZHKOdkv3Pj6V}SS7elz)nn};8-!a8uz)|5cNen|lCR1-CBZh{Q3W-tU$z1fu*{(2t<IB5bk>5(<8e(4_s=VPLn=xC{)~rT^^VYa^0(+Ib41&VJT|>G%)3Jmb-ZQi?qbd*itoy&_2BkpjJJ4j549?ISs6mw}MJ^?SR53G_tLdyqV&E%b(j9(5%JVmKvr&j*mCZZudu9npqbnpQ!qmbsOxT%FC%H!3Q^>pHJu(b=!yYsSOS&yGTgEJ2*f7;C<WfG2k-L(1-cclq5PZtI9+u>nQvN<-+~`l9(FvoF1Vh8|Y=Z-<lVi(`0*?Fb5#(OtaW43xmLa&of<X4HXXxB!+23QNxstPlKow&hL)0?t50StG@bwtw-7C?A={2#VnhW-cu1BV6(;IcHxz9b-0h0Ln(hE{qWVMnW)_7CG6b=Xfdi!U<{_wJBn!@DNIgA-oABqZ&fIoHMb#QP95*?utTR~YF-OVH8)t4Z!1P=noC6hI9pDY8w&>RPHqZ`)Wsd}P*cgEaSG#OC8hDjK7vW&W{Pvo5=slOXzBrLu6p*X(-vheu30w9%-gRs#^@{Uw|9Gk)RXR#1WAM*^@NH2_rtHPWi==9+;egLcVJR%c+d@~NpUy*=a{Wo>-F$5S2m6WJ~DG|(zJ`>d+6`V!7?6hD9*5c}ADLLi+uvCloh^gkMIU+k#S?5ZiN^LHh988-M%}(-3>7gRqGf2+eWAcp#ar*7(u<ao?Kk?n`le!#@M(D~q_=<_L<l~NRTOuXtnt;`1OpHl+qUp`mFJ?A$^m{LjK;-g9JEU_@QX<N}xHd!sqc!91+GFF__q4`NwFe@p^b!q}Na&}Y<iY!)>!413tvS<&yI;ltnhN`F_=M+MD51VC66RfgZQ$s^r(D<q5nW9G<rrM{YioZN9yZ3r%t3{ROYPD%r2Mr|jV7}Y$wtW&C`~dYsrC|O`Hn|a?lH3v)Mm|~J)_54PwKwuJ0$j!Ixq+_)eR3Cq(J~>g0A8+dBt*lo53PY6Tp=2Bcn(T-T$6hOwtEYm<tBUg#`n|tDn(@DaS&hxWS$6dvb4+QzJ`QU%&06Nx2ddpi7zZo{0~Fnl!!e2-M14`4tZx7Emx$E;g_?9x2D>8RK%JQ^D?Kj&_3Bq)IK}n&;+GsVjaXO${T7Ox&KCilM?HMXlgjZUxbfj9m&xu>Wcu?hH^g`83L2hXksekDTC=@tVwz!)B^Hl8h-Q!G!_7YAPo{T?e)HyX??MEr^613kt}k_<gA>OGWN5u**mB;(CKB_F;ai|0DM?Q`$>ckPd@HNixt7Prm<1#c<!bK1?#<ZAysRZfo|f3lr$^$UURegNs(S*utOikFa1gk752Y_M!(>ag*jklVJ?67O}7cu_&$MRo}vfXZJP*!46q)8uS#hj;JjI?NX)M6yqfd4)dto;O!ioi*)x8Y7ulm0u;#Ao#|$~nhVr~BBnmpEn8z`+`Ig$a3)i77qzu3;#yCz4Hj(LbHe6_7`nczjE<USdSVg}4MJ=+N9Ka*J~)EPop7`|_7lMfh!tp}+hso`ilIu?GYf8nTM@8UG*sd_qwm7;H$@F|shtb7DWwcqACWdMP}t*LE3)oa>Rs(j;a&k$bKp#4!albv!*L9UMPrniZW#}HFR*|rp@2@&CdIqBQ3T7ACf^Xp!9Gx=lB+n6CJk+h&_?JeGOL=5icK)ncN!xp+U<Zd#A>6$W@fFaPe9*UyVRaYwMu2A#cvqbi{SdP2ceV9zY=(dY)@rTIwz1fLi9p}6K?2`xbU7y6%=hR$kbClIl!q~<^qVpqC|IPz$jd=9L)%XfUla0iuhw_fGHjt)I^SR%t|#7NVn&qmG2nJ>0vj?<~?Sea-5^oajcQYGp{xyhnU49nphG1SHzb{L&f$4;@G}TLtzZ#aLr9m^Rr*756t#D>dEx`ls%(03Hox$*>Elv8Ak=yf?q&T0+aatmv0x79axy^eYH`s5pu|SbIm}#J4Iz8!^*UA_}|cHF==|s$X8!G0Zo(6*VI@8{#BiKfyqTIQg3=I1Q#(_NxBNQYLkr+c~l?vq?i!j$DLk>+zF<~jZ%GB12jt+hFU${OWk}SZ=I4L?304~%teNpI{&^6_%Tj~o&n{^BeNl~iy9R}cv#73>OCkds7h^VQMKZ%4^^iW9|X7=;HH#wjw-#PtP$raKG?-uO8X4C6+?dPrPkQ;#5!vwrS`z7rOhSp4<dO$NRRJ$KwINBFz*?SiTb>R!yweIR7wxV%ehb^f_Mg8U(l0gLLGugYo1!tlvbfQMA@|CIV&-o>4A1qP8KcnySMfG2_k8!dGh@PQMCk>+YA~WaX%tnnWH?wwMJQJ{Q406>QUrX+8}S6@~#8;4a78P*|f(%uz{EqU6By#yh!=Bu--P-=-A{TZG^*QXHq9De*!@-e>|gTj8fKVDP`#EVM3w;bq15GwirpXfA?1?LQBL^Ft#8Y#FylKa<^7k4Eo@|SBng}lgH3i5Vi{F^`*4SZ1|>sd#ahJ-^Fl;ayvHkOkZrxJXbGES5&>AC#tG|7~9#q>FUXxm$ngw9U(gJAvD=QlfD~@=wvsL1eu~V1TXE{@A^ZcvhS~I)M252&L{C4zU-3`bv<gj8&xy8)}CGolvrA5seqZFP7#AXM5IvDo69V0ElK5EnpaUAJ&EcV{Hzj~BBc6jnwe$#5v5=-u9g~?LRwt};-gXD%9!x4_WePZO4<-$&*+)T=Tt(?7cA2ZphmPR#RqpxJ1H&RysV7nb6N#?6)LN$GDa0vgvrz4p#a#7zfN7GkC}nupMb<FcnTu0rE<XP!UXg2Lk@EtY0{?D7%>-+qEQ=s3>p85<p}=t922j!<}>B!Msy13NI7j&eaMGaVqf9901fV^zVsrZy18y<fYv_3u0q$WV8_xV0iMO*L+Dd8RR<0{%aH_`QeRL42-o09vr_Znrk!twc8m_4!iojt(^r_$>6l#MxB&uWyzzO5a1gOxuQlvrqK;&F7x*ZoAN1!CMEx?KdXPigGcRdxar6uFO~!%~3o|({#kX=cPhwlI9ot`TyaM_qlkjMWMJV@39O+lrP*}DYB1DZd^40@Tb$HQ?gIX@@dIkDw1V;u8GYjM}w)o~{%&+vek8R-n){rIw08BwadxDn%6*aI*&n@$ch5BFc17mvc87!|Z_Nwg>4#fggF4{zsxk!QoOd0w?d8<eMQ9)hUx1`pj(6qxMpib?PSu0m}MPf1CbG{SIjGR9TKMnAK90>*s%%-OlvZcDCJEvTk0z|+Nz=5t4$bhq}YArz0AwJF8-QySKm$1RHH;dqG12qCZ@m6IWPyE_QGs5&c)$pLMdvtZKEqIJ;a5K4+Xu59EuAmGKPnEX#x+L3GjnJ@gy9q6>F_hY$;q|PMNQ?wZi+MOqWI3b9<q<QMGf`v^0hGf)VOaN!Tg>-$2`%L>PC~`CjQ61wD>fh*05qiIwSWf!1qxYf-C~8>Mc_#QQbqkbG!!uV9r|F8d8qed*20nYPvB8&W=-AWDFcsUft!tvdMe?Kl;OgHPBQ{f50%J}JVh}>Q|kj{M^q8+%tYAI`{sW8ktj-+HboOhP(O=^grg(r(zG>(G6~<MgKJRLaCqV?@%``dLzxO}R7E~{IIr6PUfUm1P#Q0ZP$KKAG}bxgbnRS-#Kmn(^B^?7Jg-=k7ot12euoYN*EK?iM?!sOWRS}w0g?KEPwk^U8q)2p!?h+FL`6{f=j!$3#sn7`_IQ(23hPYjTZF8>MRJ_X)jo1zfPQyMbvX!kok^WFMe!g64ozA$6YLfJ9`(>>{^zJq?&;Z!0<kz%OVC9h9g(PXUyLyBSLO^btkl*q%zD{QeVdJPJ7lwPc26G-5Cbt!E3e)w!>ZBi%O1)nLVP*Cq3FkGSZT?&$Z)KwPr_WJZS`cBDoF36hHVyg2FK|5Ur|?TqW3@Qlixd|2%yg*#UkY+8$3<p)#2IX2MRi7Z-H^Gf%DY$N--scQ_H-D2J)9!*FQJoQ``4M>4Tac0_iyhRbLQKiEcFlG?1DGHk9d=yLM$jm$WfSCppp>j6vM>4RwOaTRx!zg2<fSfv$OIJlr@~FEnmaI$GmTB*^iZ$~kl_bw=(;xE1yOG7nS>M~7VD2bQ3Ih1>zEFC5~PeE8w-#x!p8>*3wR#etM)1G<cB;9R7D)%6!WK-Cr1`_cGoYA0IdU1=-W+CB1=SJY_I^frR3Q#*lHR3jeg!?q}Nr^l<zAI=^@T_Mhz0RvwgnFuoIq38gvc{DXVf;@Y;`2f*MS0v{5#J6s|?wLo=jOUD8CLt7{2HjT<Sk#wvPYWS%G+BUV))BmQFNe9>OV<e;Cjw;fJ9~6O83W?7XG$i4<_p4%6kC+FGI{PH!@ER=RDUQE^nt2mcGCkZ60TB{2xIJQk;_V%cB4484W&QEnsH|uQ!@ucgf2fx6vstu1TeXn1Xgj?=r6GIAo<!0gY2D=<o@uY)1L~?*QoUev#^Ed#ArqiHbaSGW$S@WwF$7)KIOepDH=WCYfZ`Q7<cy27EM1Md+SWbF2@tpMnooZ8)XOTie5OQ(gf;IMCa3@r8FY300j+8<Q~GV6yvr;x%)F1{9}qVJd0M}T!En1^<)5BvLuFvF}nBjP87J0$q!{#V)fOoGR&HN$WW>qw5CGXe;P>Z|Mp-1@gM*Gpa1ynFMqA4U9P1v=Oy#`mWZd;H!ixScm4L?|M_qK_AkHvCGP6uzv^H8kAMB||A6U6a3?Sy8kdHHjHeDtd}7*dnb3FJEyO<x#<1+(F%o`o4Jj2P=Nf9cg+p%2pppW8k0Z+UhF+WfsvK9x{Tj3BpY-Xsj5+@8zyE<E4|MK<#WXNZK&W~Ca5igN$WA;Ne7W_Kd8;i0an3vbBU}NK|HR*+#c4TnN${Vevi+Qw&N|+bQrQ=ZI+ZDNzP23n1H7;w-(bkK4hvKrUXSt@t>>T@<4VB@GmTMyi@&Z@uJZ%g%eP_jYv_l27?Gu11HDVN<T3?@T3}bFuXU>7w^W-n^fXz`E=<3FG}sk7`E%A9B})nDMwM^d=;aP+t}`_J5sRh{Kubq~<Urt3w%3~rDA4pn^dK)Gv2KF*9>9rKU_fcj$O>3RhOsNz$>bzbg1ulss1YarZl<;<=~{%=fTzjmdQ)jq*gM3|sRZJp!x`84fewbkx$$<?p5bsuWf?*(x`nBa>)>DDNOjE=AJcb8N#1$!bmRi-79AnDWRNMy)~bMK_6x&rRESK^jQY_75fhpKgdh<6($moaHK~tgQSrq|A<_$$1)vKsh!Exh12ZQosBD(M1b9#Kiz7$!{1Mfpaw?@F+Pi>U=(g-p>^erak}uaO@}k4t*`kNVG^~NDrgT9xI^CQtufYVN9tb>9!k$ruD&iyrgj;vOdlb9?k-zRR?90X8QjIbyaHf)yo{k$8!3>?J443UPe_WH{(&UB@TT+>#@Ic$-3M`@_%xlFO1<a1nsNONusCT5=K?9xSksX8k{SNdKzG6ef_v#m^7(XVS8=b6mbVN#pE@1%O=mz3kz-rwcD0MS;Z@kpLWp;SvXL$5F<0^XU|2RhC+EHzPz8irkofUqin<j1%Zl=1eArlD3u9>l(W5C*TL}2qY7gj)S8UY!?J=KKt4KgV<uiN}g9N0Ut3Rt=*J^dvdmuS43>;=(4=UlUce)^U<;;?YwZn~=M?iN}L8MbRErbsZzEj$)R;|wb~B&T)E6(zU^%);^xwL%!L%Ao3A>A<qCv;!gX9}syF-VJBf$clnC(tkCd1JEMY5oC4o@5)=1?K?&fviuoT7a+A{;vCq!jQC(hg*Y(kU8_J(L>W9Z)v`F)23zvdx;=_kTSOj!SlgIMtmt!Ov=8QWix@!N+m6APrWTKg*$Gvn^PUL?ds1nAKwYjU-Fj0Ktbsy9%QUr~ar5z9g5SkRl1z+)xFmFwNkbrl=_Fc9-PDEgy`t*0h4Bc{7y{{@YObMAo*M<13>{Gy^g2R8GFbrI9)8_}&j+ug!Jhl(6&b{NhUm8j0(9tdi`rJKKkbFYUj$Ox5LbwZA;^ogHC!+!sf$Z5Jgpc}U}(jFD7$F6fl8ZVUeB#Kd_;?@`8JIWUM|>vREE{vya3Z9qL?y>7xQ4^J!gum<_|J~Ww~$d4lpo!;3luGp&@x%;*DY{uv41mH^H5oN@;RdzOQBL?}$d4k${Y^`+f=5)u-JZ2?j4;KZymdl!T|0#F?|83nh+FRKgp=2RgC(q>X1_L(~(s!@yn$AbzPEtJ&^R>@eaID)eY^{QcW$M4e7kj?1jAhC|kN2D{NMbwGO(tV`XD-QPpKk@0pBY}(#WsNsl!XXasN=6gyiw{hF}$Y{UeAMN4i2s=P&D*DFGJOVU+qQAK&P33aeC_@5h+!-N%@$_ZqO@w1xo*<Thmog{p3`k%8FgSQPOwQJ|ri!oZ!~%x91ff<N6!P&F3SRK+U!hjO&*oLb0?Q72SO^SexIwhc-~n!vAL=2OeH~SpG8z>Ysx~7l0_saT0vy>Q1x0hiiGh<rI^gY~Vw!O<XAo5QI8F_4qA`##?&@q&7^_Pa9BHN~VNduC!8V~#PPt_+h<Oy6?vKe?Z7As1ZO6&0LoN5x6A>{exI`5B81kjx;>GL-WwRzcj<k<xy1plh{RY?xQxuhOi&^t<9%N4XS@N8;@I)wjiXs<D)lMdfX6Bv;*tz5|qZQrgTN}No(^;F+Ld(rmCoL-gJt$deOD3E>3VP}}K+F(G5zA?D)bOS$*qX0M3)h+J0evdyLaaKzV>X*1?xxo>ytt~1wDcPMZ=jDJCZ8It`Y)59p2&f9Rkkg_OdX1b!cXJuPCOs1cGnE{O3KfH5t2w-L%`d{TkW_9fbloM9s!GeiVMQ+{nEmwgDyf-99Tjs&gg4Je-w!b@77i8gu%aHE`i?cZUi|y<gl1wO+TV#lC>zvEmZvh(^p2j#1i*#6J(`Vu1Y~KLSe$hvM^4JLQm3>Of_AP@R2ZO(T27FhKZrwfwU;l2Q?L>DgBl5%DqJvwnge3K~1F2o9s`<#|mHdMCF*YpyL<n<UfO4g5P3m7<%*9pNy$IQlaZw`G|<uQcFA>#S@%6W#cHF>;dDgV^Rnf!Wn$XGiEmt@lz<;L!rsIn|=hrPqSdLVceamiV<lh5(vU65T;`+;~;#C-(Wn_(7518Sf3%?knu<47A}w$%H}BsYbCmXP;wHB1(Z~D1<6aY?0de}gJ=C6E05rMI6-aJoJ|*aC@r@!Ix&DmMPl8WHIpaRHe4~iUGqI2Y{V@E_^gQo(TuLluEEhnY<ibD^x%dSu=Nm0o@q*X0S#G~DGT%|XfYCOoltwaXErqfR!AyGNEe48OAvdhm?2)Rpbjm2Dkyy7&QIj`J*isn5ggn!G0mbx6*|Hwtba9x5=CI(mS<|bApD`Oxf4h5ts#dzk;$%A29%=dsd5=J8jX||j0)rdRdTGfL&9ahGt=_Uaa-e<1+qxuPe!59MBK;7XDvSYn_f>;l0dP-<GUhIrw$@BK;MzfKk(#G08h)6lb`_T+Pa<s8oh4<UMvG)N*WQQ!?uVk07TpYwq^h->J|$fe8J&~wftNGd}%XV&j^KR*L}Cd+Y@~m^L5T7!aDq5bJ#Xu=^d`UU4g@g5~>0Su}uvyZHkDlRd9!_R*(M#fZoDAQi?JFav>-N-mPW^;kqCLtcKJ-1C&9MDBY7Q6Xn#^`Vrkd4RvhJ)aeC=6^U#ZsTH#<x^svQnzjjjkY`-&IG#Q<=K<w}R-jRL#)+Pf`sxixw572sFM`}}k@5?hawX-TX)zGrn4>6UW;6UQzji4D3QuZ7$LMRVY%ep4f2Tq!W`(}47A@>%TT%li&(_sBA5}Imb>$HxMJV~fYtq1%TB$59>4-|dNOoVSDp0nhg0{S!sLK)hNR0h^H$lItOHj^mY{EP5iPMmz_TaI|-sLLm45Zc@6l_Lntz$;Jv^f-MAP2_OF*7Miqk;|gF-<kNtU~!hmkx`6fZI7-*sZS&E&`ztfb&92UTDgyTkL)G6Yg|{YZs*;7r}Rh7FxnvPE_FGNe2zA8Y<z`KGCtaG{daItU`TiTC_)acgbKfg}5a$+A~&_+JWT56b%V-B;@sz>Zv(goc*4a9#J~K)v*<16rE239S@B17Nt!^JwxfkOFFPuqqzZ7x&?u&6t#`6rxvp$BaPcYSK<4}ya4{dQe-@xbbycntmblM@LZ#r)KXAF_PK#zpTK7E^iQ6US|a^RZO5m5Lnn9u_2sb6Sxokz?vUP8*aVO}>wvau_Zt@rEZU3~JdoiD3t>X1!Wk+UO$Ulfiw>WZQkiATgiK&$03~1)IGM$~ax7g*!agiBnuva-KEj^A$`CU6bDFBLTHO#FTJkH7Bs05*=f;9i3)xb-wNC^CLJH8?QWG<VFraB^62=Q~pE1BF000-yU`HFN(}U3%u+ux~JsH>~qL3S)iCVk%z9e7eK>+aGD5Xer=WYPAor17{Vo;lDvmlg9KE8=ghCyNv?Jd)K7ZC=GjoG*&-B90PaWT1rhOV7=evqnhP!&)s#K8Vno$32vXI&WuMzu5nn3EV;<1>h+%r_m=I#KL4-ZC>h7)mM=7Z?IT8z8YWS}vSPlg`1{$%Y`ut^qB&gCI06jr<1OUfRGKz0O1$>7bzjV12_%P#DQ-pbVd9`rv9w@ZQ4Z9yQZ7T2JYuLlJsoU<U#gFxE(cXxeNkp<$pSrS7h%F5$gJo<t#)6S#4B)nAgt;-51g5ggfrj3#+wvPEj3mWadwDjX2#nL<xOc$H}VBQ>}!0w-Fb>9^88+9*vZ$fUVQ6UA`x(3>s8cZB)0KPf2D;o9}6myoNV?=={=Js1zV3+hEVW$X@zmwB=p1q~m86}TfraUE&9*+4X&;5WcNE$C>$`r{~X1Idv2oXXCj*#ZKz<V;;Tl~|7{g(toR&Z1sH`h#jy-1RwT)?|RTK|AOaX0-tZ8z#NuVMGH7oI)xk;ah?qAqnM4GAqUJvrN%^HG_DZrbis00FXvvDD@A>=}v1zSyFbJsl(Sm?E|`;;q5@sg95g6t?Sjo=G9qTcycE=)BZ-mxIRop3e-ESxjhq$)oM(%4{dvmB$K`O#v_wQdk#THc`*8F4=>ZmWVf-G5QR@}M#@P(MWbm8KpmnbQNZK3w!yz)Y(+nK*ZO;!4cb<;c_Q}aMx1(`Dk<lgp#IKTj?8hGB?-jDAv|J|B4-U-4ZB4vQMqA>OhI&e#btd+&xkB;r#5w!bdmG{&Tq71$S$P*uQc8$F}0vcAF|SCs@ZKD)OGR!Dt-*;oe*Ug^S78)*h1+wxYL$?6%vCGrcReSeM<_97u_TJ6k1M%K;+R!XzpO55O<>J7Ey)JNHX^D0tRnkCr6G!K-DwGlVNY3f_4Ec_`Rsy>4N&4!E%KB?Lm6ou5(go1-^@Z2_fAuAyLH>9_ETtd(e`gEpy1rqm==>II6DDBxyZDpuok4kB{l3y0POcY4V6()4S5^GGSqi@yVc_bnGb{^C3!ptar+pQF(eYV29>%S9LLD0%IwS62&@`VBx*)Fz``uq=x=UXV6sYU|*Dtuc3yuXocNj&qitcVIv|yafUU9MCKMMs}H(U08z=OaWSI8q$Y?0;|Wi8lps0$-W6O^I9p%z)Cm?7`slzr7}Qi{;5k>XC+&)|6pHPpGw{7e^)wiNGCwM0=`ZJ0&_al!<U%G{rraW`A<?D42D5k$K$_`yO8i<?Pm4NJC@zt8GM?s4jU}zwOkzq2qvCgMla}Hx#&Jk4z(|~LrvXo6bI3#6P}=&^j39;-M_P0S<iUinq#-FjQn165(o}Al%2{j757mAEY<gyJg9e5<7Vr5L%I26XT>H40FG6QVM>BvJRBi}^Jqi~Y$qYkN_Jgq%wj;MT=xpr__VUQ$n{%;dw$-j9B413gF)99;BGUp-hh4^6=guzClHhWnS-2?(<R)ng71CgBkab#0S17`{<T~)8*6eg}kR)4ShbSKcB&<piYgAjssb#Yk@jkdzPXW6Jmzj~P${i}?DMTpYljyzzM@yxLixNsu&xY}QNKTU}535KAW?LSFylWpr1wz@22*5MOI%GUgCVjcEXVf~{ATa`RMq}%76sYz*gGmwL_dOj)^olbqOXJkK!s8JZ6q9^J3!L2ErQ@DXrP2}+W5p;5a&TS3265L-s{4D$g6Q!HHi8w@j7Fpt0%}#O26Hf8wX$Q~@C7_SbN3!0HZadBR+M)_$%U)9IxGOLTN;!@K=zT=Mpo0i&|eyn5NP)PI}fWz4&%-cX+ehKyPEzZWl)OVVld>fQP>v)r_=-huWzcLsw5ZUTVF^2gPJQIn0~DAuO;4DqbgH5Gd(wTgQ&|1&?%AtB*qQ{BhVBGbpjVZ03ie(FijPaO-Ke|22V&)VNiJ_7FVEr6g$#j!Yzi#xwLPLU||hUn*161t)&u_FxHA}>JV>-Q=$&5(MpiP?3Il5Qx{)_VS40=H6Yr*)qoh(Xg&STwGVFb3<Uyk&rMx4I~^;PHrg{8#qng)6bydmVnQ`|#^7I^^dtKAqJ$&UfPoe3A4p!dU}ut$Q7~dchWuHE_DV|EG4d!lqcx23&<-wu3JvV2n(700{N=dls3zUH=xYQ?!Z61tZ9%E*T6`E{m@;Immi$}65r#rUN}<hiwQ&oSxD&}V%Kj=aDxkG_i=+y$076sM-(Bhf1#Hj{tXE(f<|}lVU(J4nuwCsvqr0VP5C<j<12;zj$w*xXWNXoa;zm`nGCUk1uJ$S;RWd)MV|9~&pmC(J61MbUaV9~kbxNfbXxAj1;CU$tI(nJ82m7E?V*tT9`c#<1X$Qv`Cqy5}MMTeak0f?4Yhw4b8nsnrNt!I;Q(j7BeFt-^oph&y+Q-+bD__AlM4B~tBPD6LHk06ibt9QT*!K)IPRz9Nfr{98#Um9LGm^<UQoY^5=?U-!r@Wt`BJGfa#1M5}LAg1^J%&9ZcM%=KrKXnm5aUWeN6%Mrrv;rS+mfv&Q4MV%H4qewJp-YaTZ@}apZ(c01&uUigr=OlEwsm8Cq(rNgu}rOoJ*6$0FFDH6#hd++ABMt1=DX2&y;U!J>b|UMX_BCa1WjTdooTGS?`c-<oLL5<`5A|8w8|F-8+RQx^4RGkxMd6CoN!#01pcECK=&TpFs99(`g?wdua{go^Ga!stYm58D7;Rt-N~;(b!TSf4)2aq9bV=l~YNP*3!iq3nskLpk<<10yogZD_Ns$h*>I&Hl#%>E1D*>^^DX2lnSG)CGgwAnK)8Y>43uI2Ha(B)r<9_Xh>O4Hyt$8)s?hl`g)!j*J8VXr(w<E<TyMe=Of*ugvffkp=&6nK1(F>^@Mr;`;6#^?k_mD$|d>YF910**{&f@)fv&)Gc}B%2D&A$FB?Tb0P4H^@lf9hT0Q_>q7E`zojVR`Y0(YA;!s%)=6;l&!z!$R%>wk<WRHojhRmuOzsMpa{xUtfOPaCphnct3GfK091)R(_TnE{+x?p?8s((ErEQ8w94>qkq>q`V5^GUlA@<QvG(oAYaE&Gvgi7a3MESc4-DXgrK10qh3=vF3E<|lfBPp(X~e?e#HTaoKoqiA!E@?yO>g%VX?eN(_%@{{U|bznNOB#j#=;1;IAl~~gF(*RbYcaT{>JLx6{1~4tC=S=Z~1#Nh1in!oid^I&R2p6+esNzYM$JD4jDt9_i5lc^@gWQCQ$(89c+kg|}-hy)I!oUcr&%zo7;B7CZg)QU9&!o&=1G!DUBNHG4=xT$wLeomyUx^yZJaS%WN=GDf%P6a@=p-#vWVfifDBi$KJRwa&HR$qQOQ=bQ5t6BqYVfI7m~f&1+@c4xfs^QPIro_mq1V)cSU{&)kTD$hC)S5rJxz9ryr`4Hz?t?O-Pe}NJ@v>mosM8)2m9WvWQcYTl^q2Q@P3??pfsb>cJt|SMeSc=K*nwDsk9;iIUt}{x<XpKwWUk=gu*}|p-kfOB)XEh*BP?eGTn@!0EL$abyd?ade6*+RWegP(k)8o&JawhB#%}HF^P=1Q+*a6N2YNx-zXf6E0cJyKr&6+5DqF$1uPde9yg1n%VDJDretRXQ243Z9BG_9f!ZL?I5gqt1d1*Kj9N4S<rc%Ptltb^lL4pGoh;MaL&5PTmyGG%#a4-eGv31?5<5!D!D1<|QDZ@ZOBGu|RzlG;RBSOPfu@vNhW^fN5c?6u$w)|jX<*!HV8~KnvZg|&L8;v_knj2;e7NY%$1QCPhrS8<UeGEbv6ssRsFLD@N1fMyhv?g`NIy1>EAc`wDzazTT$8yjRl_a1S`-o@hucFvA)p{)g)S6hoZDzd1YEgLoq;(GC-ljnVI02jdlY@ad+jeUjrPDdY(H3wGXf?F(t~X<xT)<KxcyacL;#nTD`f*Mo2Z#X)2`&ZfkxE8uF%zkmfq9w%xnk&&yx8ZFa&D~80&y!+p8mC70xhR5{($V;!yDnj3&wyTr&rcW+&il+u&75ibEIhS?dzL9JlZqy2xzB1!Dubep~~R4a^5-i5Wt~B#Hy5v)kE5smm=jT!y<ss+LFtDAG!7>*)MDLb`bx{wGMb7)fFcVf1`MvN=-+s7H+ldDWAuk?7k6lFgvd5lJa4knA10@C-o~N8K$oC*1*T0qd?wy(2`V5d0NGcMf7m<Uh#WpW6RgJoTwP13Wt=QsClL*|?C%*@4-DWUr}Lo|zLkIEtswM9zs|EBEmP*Lq}8YALuA(WU|L4J12*gtaH{%(y(byTHr##5aLt_dty_4o?b*d$`7tx4`MrItV#MSJB4=k}aY{k$xfp7}SW+tc7Yg<V`y>3MZSEuB_<FUD(~bL&#%H1y6LSucQL}4Aqk0y7C7gLHC&XFtl_){f;mZB2?NVERd4im5HQ*Ct_7Z3V0oEoX*j=CT73`l)WSWEQG1!yF_xH*Z}0hohcv)GMPRI?K)7|8SY|KAsJ1Gup^3};R@}c8w8b|aoIY$>AXX6sC(h0ukvp_U^H@lWWj%O>~xtksm-fG(%kRVN_)mx<3^oPcr{3L96G<8NbiUMD;#3xs~!L)foJRiT}EoGr4<vQKa@+ge@jjHdOv9i2kxKN#*-1}B2_J+GYX^8Vn>x$>J2O#G=cQmn)o}gY++~Ge7w2Whd?d48YftlD?|QBHC56`pi+jedJ;-3#5t0Ns!+YTpjh|tnkq2q#zz3g8_6SqieKL|^<W)D8$O9-O4{5i#I^X~WY?BTZZNn&TEXX>sq;jCJ=s;>VB{^H(V|;aG#;2GwX>nBWwc3cW2%WNHF`?&i3<+`+a>-S-T69&(3vBVuvS;((C`?7t6DX|wnqpPzEz@sMN#Y-bET31gk}~{=@`kP3k@f{Wdd$Fb#pl)ztS@qd`!7N$lArg)#Wu11o<r*pHI{a*%);2yuFNH=%f31N9(M9OfdgQ%{y_-O<$Cz#Xtg^wjFp`#M^|!0F|qB;AVJI*~zdL%?DEk6<c&3_W=3sOagvVH77&GH(YMBN_?`v6irA|A%krZt)u6;XGRM&ci+P@2_VHtssKj=y)w$_#7Y#jUlECiO1v}S2J%C@Ifz0<jB)nS=z+!z7odmpP#Iv)sN+8ock0`MU(rGa5`Am~aW6-X?!w61&an9S+Q_gh5y~OQ*`-&TR$;(Qk%`wDC@b8*FQIj5vILZU4~V$HazHH=r~m=euQ~$C-s7oH@;sOhBhyGJoUCv>va%`}O@cWnLoE}Tay1kvwt%t~nE5Q--DfB&)8S1^agTkjAis&34XY09eox6QWsjXCKLvGgkubp3uLr3PC>wu=bb`vT=cd6BT@)JU^+bBz5fM>0+hPB41HrRnq_^<r;Y%TIB3~QLXjJW>|AANb%+ZAV&2(hN{){Q1&bLO>^^5>arY1pBWC&Kz#J(f*Hw~l6Xz>g`i_&#qcIHQ{Ti}r_G@Pd7K<n}efM`#sutf+B*TL6e_Z>s?Rl8ZT9effGc@w>Yy#lz*#0-4-JVvE#^#KCfB*1yX2W`#Zkz<fCwm1ZACw*@%LdrpC<;UpV<-8+DiSYH$HK%O=T1tC<M`W`G4P`!lQ%^s7^*x*eF;x0nN06FBp!pzrHuQ-Uk%$6Pg=Dltiwz>XXBX)39?w8zgXgWON7Nx6h-?*0a20Mvv2bOY{f?-j|AEL}L$4<0+`kdoC-fVHwr+3`*$O1wn#%S-WVcjn^m$WcRC&q?mp@^s(*PAaYOXLE1Cbp{;GP)=?HiFTtX;vSS6J#O{G~K_23ZtDw#r&&VpN9XYagMy>}$;C+LK?7X-a2?4QYhzEcdzhF~nGjUa|B}(7HqcGLm1|jn@+W$1wGJ#M@d>p)dpCyhs|w*>?B*9g(fXmMJtL{6J)%%4?9A5hoakY}Nx^Mg4;V&s3evuRKO^aRh>i4p%%zh-{Poq_n%iV80`>iIzu{FM8G_pX9+nIw5%Mfxr-@Hu9;R--N<dEx-tusFrIj>N2GvPK`N`a*;gHdz!R+6puk}sa#h6m4OaC&6QV^kr6s5oFOnpI=Wb}nS~Y#k9e~6F)!mAk?ktMrno`_k)1-E%sMmk_AqA&1A*g4VnpdfmL2_y?RP|W8m_?zuD>I)jl%$`eArp-0Dymjze<b{*{F;ysHQe_aU1`tQ5QgWpqq~g(wFEyc_c)(npxn954KvWMlI(|ODn_L+kj3Tks(`x1PQ9Sjz{Y3J&jmNIko09I;0^genYY)1Y9JItq3APu5xs`8<D9c9f3-dnQ}vg?G8Ldb&RrtnBM72g%7SIVoYXbD%#SDg^f+^|3p2CdVjbM#Gvksl;RKIVYW<J7iC@hHzu1}1NKE_hLKeVB&(NZ)??CqG)UXM1tmE!+0kh1()}^wnKUX5cr*?rswZ=@NEdL!_E(^cD-h9oieiIAEEKIMD2FJ6@AcZ@XHsA|)}UCRVAe5>DN?AM!wqF+2En6aPjOQ2l?k}G(F|^Yr)#Qr`<SS6Mu;__Y|Tfiid*WXDgmG(a9Vnl1C+gmf;J=_fwBR3ps7@n!;rk7z=crjsPOF>+?;Mau`s-LXZ1|cLBLNb19+F=852^TJKQk&wCVI2*j@KA0SpCOjptpf69&B{Tnu{@{R+%crMnZ6k8F1~+?Qbl1f>Qvpq>{+V$7VDCiWF}!XgOLbVUTY+BcrsDNJ8`9Wu0{Zj25<j>x&KvCxuwOx{KA5@-c9bGm>4_HJ8h1kh)i=dQgeFmh)VepPeMvL}Mv)1%_9uIR=dV}?fWLw^B)!>~q%5iHYGkWLPgA5Kw{EG2byGjo!fJ%QB0OqeUOCH1I%qWheoo*r=wd{E&+4Nc4H3L_@h4!HVCi6TuT;#wd`DC=M)de%b%LRXodNWfL@M@mMK<b!C^>!&OLD-EQt4U~aH{+3K;$jaXgPbEf1HtNU*<z&jmHYj8V`WkRKNYxfG<0q44Nd^uiXI|$S9LO3OH^rSgU<5%!qtKtzpNdeaTG|#pUE$uNWk?SeOp#8QilOGas?|Ce0vX+znYXT+%cdFvgH1stISUKo#4d94D2;1ejX6_L*-r*xUb$jW*_qj;H0{AhL#9jsxQ!-xy+GusJylbBBxx6^pl->N1AZRwo#Bh#NfgW$icrv#0BfkDvOHzR9);6YZX(^)Bo&&|!CW%v2P)?9{-MM$7p}-Brd_<W^u^W8p=0-q95x4+-Isc1kTgwesK7g7S(%1)rdhy5gWZF9XZqHfm=x(bMAR*LcVLYM|H<@&KvT4*Gyo`iX7FAlcn}@|pKwevk^W09{tPzj40hTFP}r=9!<?YNpp@qoT$ukS##bKRQq47n3;xhF$15>lOBE%s?4FLNibV|GNwP>yL5o@RvZNwOG5KPX)pCf%G1#H^65}_=L{?yAPX^zvX=%{@-NGSza!Jz-e}0E$Z<&G6`v4i=v5WiIc~Zb@BoyR@2w#C^AASgF>fIa_|1rH8TP#Exu<R=cU%;+V>($;+U8S8Hj^>`VlG9P3KOGpjI~r38CuhV)z_Qh#)}WIO>M+H44|NV!mB>~q?6eliiopfBsZN<d1M{Pa;8P0#=7~UI9?8ImiitFeq+Wq#-)u!_zv0W?ikEj7t@;`U{E9NQr$Dox?};7MlKBG+G_Y*KTc*#dcIj}^D^uOLuw@hgd@Lr+6+j5Eq1s65>;Q9VGe+E%LOQyb_oV}-NI=s?0j@jcta=K4VX7!1A{B|Z!s@&OTBP(sj0Bj=){#46h>Y$rXINuC)mN%~>59>7KoMQ~HArkB9@C-4lTa0)y%~*$0n1Kgk&922P3hh!r{D^Mwm3!wXT#3Q3(pkZHU_a>8R`@LNys4>G{u~I`K~6mApB)Mfn`6gAk2^64ze$Fk=W)Q^Nt`wDc7>&6o50=iR{oGf=(dsPZakueq~#Nx(Ow(4ghI>++f67p*+eOShk7}T!qffDB^%o1Z$m5xxuo*22xcrBW(MIWz&Odq2{ehE3`=?ZOVXOQB95hpW(zlrv6Xn+nLNsQb{%(>L<bvC7W&Fl`{mIX93p<EE|glNE6vA^1N3>Riyv$svw~~s88|X07zWH`IlXipBk;Mc2Df&%-Gd{(p8hfx!zNDCLeU+lWFn5DC~-@)KPREo+xMalx8#gMsBWl4qQvMiR#svc4m(#0-(-4Iy@=Ig}I;%ePp<x%AB^vP7k__I}#rCRXCK<Kpyi-aY2uawtfaKTNkFMcJa-H_1tK5Ygi`?yy2vGddhq(SVWJ;6(U{4rPU3{4=L4!8PNkQ+M>l!E)Oh#+UAkkZh*Uj0Y+pW>H~aSI_YM2tS)q>B-}Y$AjnaA_6wop8naT{Ab`!JWpjnXe0ZXFq11eix#`qQ9>Ttv-5fAh*VkjqRq41_(XTB*VA<CAaX5II{@@pxVrI0Tl1e%9E$RciJi@q?E#sHc?7+_*TGsm*M2fcQTegAR+aiM?H(x^#Qz^bP9>j^O`@7H~jns;cEwz+||5gA1bh$t{%3%v?WwN?rr!s%^SXem|qKu8p^t2?CBt4f1S&`#0M0OAB0SO_qoZ1*~84P8n%d6eq5z2y$6R+m~!gxe--27UCCsFcH+B#FmRp3hp+(3r}Sm;@I22$)WpvLinsfZ#n7Ge+Y_6dGi?6u{ZDS?-fIRC%y?yOh0^eWHrf7!?13bSu~W`SuU2$n4ZC(%}67r2CtOD;P^iTLlC*ZqFm6cCd0V2QPBH>;WRZN_-U)096zx-(HY%2Jvmf!K6+NJA_VSfYwx-*S1v_;3yHpjBlhs{qyZ6+?J)`OElm@U9`B$FOTr%(<Fh4*wYxRAgCU=>`O7)gjX(>yh&yG<XkuXTpd6{2ULC-F@_C=6HpaI1w64diYCuws|mgK<V7e1hx?~-8xH+GMY06m~wqvvfbifG*u}u7((RqMaGn-`3CpWj0W-3akhhZdB7fTGD<wvGapoQ-8mIxXP?z8FKD|vL>PrRz@KNrh(wgc=@pg@@f0Z8S`1nEN0x`o=E=uWI_L$|Ih<F)9?!8_AgK<(DfJX;ps?-El4$Nmd`06n))<sim(-q@72w%y7-=QG8cr!{Bl-JtBWK2$vL@@`$z7$N9i$`$R-9~o@I@TTwht%!7&(KP0f*USl6>T>)MK7AzRDc{)a*JI3et3^D74*COF#jgU`#}`f$7cKSx4>c6r6HTshQW2v8?w5LsEvWr5r4Slr8UA^HTmcuT&FIabVirA>`e!lsZ@K?=1%|#W}Qh9dXNu@pJs*JE9FJ7;`K;i!q`*a=;TEhjSY#TdRmbca2c!{Cck_#b7s=`>i^3cLoHm<xnk%RwW_aBYsp~lPf@m^Yczs);ztUj*ToUlF>PLbL=cF>2u`e;={3X&f}%T4!PM)Hhcb{QHD?y;&*JQo8#`XL@r39l~Y1m<(%?!fy^Q2P0Dr^Vpv>r>N-5jJ1TBA9bgWrRTirBM2g)=*<hF{d*pfgLdu4mAIY^j9ay4^!4!xgMZ`y@oBU47Eyz-1$(;z&0k?@9za*@aR{+=+U!{&?#Cx`s<XiF|+S@!$Q_rC*Q#Y$rUU)1=h?>L6!w8VcPy8Aw*=7gGrg-jUXKXBIBbSUIFy%9>qy*6rd2S7xVDc$HpI3b)ThqC>hL1MoH>JB%T>wW_K}39jjMe*7rknSstukLURXV0Y^xZNY@I74n5Yah0S?2hDrxJ#iLG|Kl^`6P1MKVvRtvQlX=x`$uG9|3Q$bcR&W$6O>PeiCALHwTUcNM4goyp$*=43;`f%3VcvlqoePEY9gdYvJAI|&yyNrnNW%~v#PRS>9vn?OFGYufv>kbpA=mGs=KFsWq%3*{DRz!dxXJ<LYiv@Iga!Ltx;%((u}`vt&vN1xEgWDd4vviIB|t12<yV|1V0T*nN$C+Bc2C@<x9!QbPS4G`mcpDcB+r(xIS2pg1aQZCsLx&wh3+z*LCB4S5SFk9XduR#5yWCN(@EC%vhWF6q5H6<U`%wTKhg)jEhNAQo!S#<<dd9f7gSd)fV$19WHSr8;!r>mfH-cm&<h}XMvnsaMHZZse~$&L&^yXeS{V<YOwF*~FkW&zfu70nTD6N0GdJB3x_BO3g@xZVQMloUvZuf65NIkZ&I{T0!zsb}_uDDDk#S);~^XnQ7lHouJCDP5wFhO_j&T)OV!?ynkG+W@CNmg94|rC`p$i)c#qm30LnD|-MjRK(dXCJJ`1Rgd?!gQV7UaGXaH)UGPkNGCFp7~(Gv1CEM^5TdBa_f_F_*2{C6I7*exO!bxBMCpdia~;S~UNI8tvDi^H&7|XljCt<}**6fWA+52rLvV|aX%MFWB+?#fP5IT^UuxlIyj%!)%Wbt_l3CY$RnDvh_&z)8$z1$%4DSfv!vS2+)jV%Xq=8dx1Utjg@Fu=gcm#yn1h&<$kuY#=Dc%-rBepQRe6{t?WblQTe@s~o*2f%;(cK<v!WuY$r(iW3I`{49_w)rCoTvTFt$C|ZJR`UwrZ>yb7wR4_p`7Y~wNM-^)mJ`IN$|-ewnp7lhrvQF@|>($%nCX5y50Iq0PQ}|Y@{5xwNu?RRMyK=*&-ZvmL;l1-td}kieguNEwrE6W)-}l<&FuUnliJG&b8zw)jl`I+m!R=ZztauF8aFgt)kSm5f~0PZ^a`tyT-t{bGLy|@F{a|A#2=VOC{-@D`I>-b9yOF;4(VAGIyr11$jM7CSsD%y{Jgp6xR@ko_wTimidcslTeKJg?X^kecDFn>q%kw9-S}j2y##{-kgh&c3)7CIJ`O7#-QQpiu5ywvePcTnTlfXjapF5$W;-u<^g@kRNAlp|2#<9?EE2vTaYE=k5Y@+3ObooA;dhGL$S<ZJF(NIc=5|9fUy0vI%Xb@K^2|STRDU3lo2F^|14+<Gdxvrdx<b86E0hps0^z`DHSPODoe!u`OFbi+i?{;FC>8Sc%-oJIm3egG^YmMSyRktxDhy37zIY*(-n^F(FMisFsV#rVNa-!1%&I4#i+RT_hH_ZN&S=@a?SSs-c#Y?!mo7{>7q%UweYiAB>p%yC`j#K*F%Q6oa0TG4Ojie3M%ieMq3sN`+!=4D^B*-0dkHQ)h3m~B|4NDtA!J@dQO!pz--m6lh+}kS~h##Iqt6U-&r8?QN+^RlejZcmf68qD`bWX)fRnyWNi*k_OWG$4*7U<vb(5m#D!~cvYj!d#f49$S;(w?Vp-2+P{AugWX%^RPPTZkyd}!$06%i~f{!!c7@Ta7Hgs(hCLSkyjS3-o<9Uc9>lk}_H^6WdzD9D8SF$8BBM4VKOs2rEt8v&IljevicaL~y_AyvR>(Ckj{qJ?;nXN4qx<NebHz#|JAv@U+0mKk1jBRMLdHcx<4uvK~`SiBQ-ct_C(yNiUB9%Z~)~sz&zM>m)M>*d%*-GN#0wbmrYvlF0VPv%sX`_AbW&&J7{es>0o7**)4q3Lt$=in87_B);+O$P$wHN5zmW+=-*gMJ0)GF~+1gSACLKfKPk$~rPw*XvC+px)|Q_3(xH5Mm(D*IGr=xWSgBbg$?lW#3fc7%Ar%#Ey6f^+@|N#Al^q}Wz0C&!!zC%c(B66{j2n*NiQ8b8T9t0*p?`Ip_LvS(|9?~_Sqa%VX+EJZud2iplhfXPCbpzIfdMz<#eC>ocP8`wh`&M^r-Vg^hh0|Lu%bRYz1jOp7^9QW)=jeu~n1+a1!%h4ysjz&=rlZbcNWY3NZ#!=v1LGN0yyUXBalMSDqS&DBXb8vb4>*#>Xh#gLTr>9l$;20$wD3DQ&=UnL`YQjmB?!_Lf+Iwa9RD%p6D4UmkqxN*+ilETe*Cz5)6z%NrVN-eU(5c|6?86LR_4Pahmn^0nu!tyr8G!o|xT+&><9T2&7)Wk(8e988B*$Kxd1;Gm!{ThOBWl7LdL1EqBpIv{KpNF-x!SlJmNl$l9R)6<Q>11ELpJ!A)`JC7IXEMo6GkXn)xl%Hr1Iao!AZ>XF%x3o_{i>0H$LKGGzKy0&St<PC-MU2oyk=iU2UmJc*ncU+Y>xnVv|5jaSylXjR`S4>E6LK!lqTBb6$eo@y$J_I<)B6HYkQG1_^G<$RolN%84Y)(LH>X8-ZEjAfxTWM2I&}>b_-gZmu+S3e)(x&s~gxK#v&^We%0*$vjCa_?4NhrprzXgGX31d|~a+aSKWGObvUM*o0i3EhE#>HCDqma!Cev<BGv(EVSo6hc~qwDULht1tcpJ?pYA3`!y>UBmx}EkXMK5zP)RbZ3LqL)YB$_mX^CagJGCIHd9{&p{1BvkGIj^5JfjC@#ffF%4KbxdxmpCaiJ4iCk-mY8Akis%X>_i2zoquWYe;v^6@XrMxlHigp(SfWzRD0U?U#$m~#3Bx6qTiM2&(V>wxX{&Sgo(#kRwBjo21h2WwH%=8VYVAQoagMx)C}Vr*!wCR>|WmX{{e#6?18WZNk1RH;YT$z^Yy8HK0@9WZ;&m`D@`Ms5n`TOTF9#9Ek8p2>@8nj&eEZApX6<YLYEi%q-!QB1=cFu-VrA#kx}vc8yM!3H?sX~nb6Ulc5Si3&TKBg4^IZ|OQo^)U}$Ns@;z-I-gG4m)dC>8(?OJ(DT}#=B4(=OVuu%kYS&S4yF8US&c)CkBK2?U}_(QKxCeBXLS<B#$@V!(GT|bkPXom`nbc3t%@VTb8%hIvy^WI)C>WWPpfj5`%q0KilZ#j8~yP>ijkXz4NiESd>1yxy_6@SWic`y8*mW0YV_RLP7Ce+?k6Vi?HOr-IIT8udGvudu&02!Qnp4h=VR=Y6#+XsnRX)WXUaV9!jFUWp-y_zxAyeJP})ney_ALTU5b?0L(=qG)H6X^MZ*H1<;=^nNlCQz2zaA?4$@C&?bMltwr-%OWR<vT5#t%rWEFul=0?ktL9uy&4EX>;fD5cR_6oD%r=a~8KRZ!Wl48o9L?*C**J5WEy{!e!4^+x?iMI55TKfHbcx1%Ej^e;Y!sMnYuNVo$i`XGVCTEQW$#%iM<;O3z-Vm#9<0Df<VC?o#z%k5sdji|i{nYES6m(gx_j;~LG|t!*@k5uZb)@bA8H&^sXN-nyVAyx3SQuK9ny`*39!2;FTq?}uB=bno6GT$-$q?8LsWRwBE&@}w?@F%zGBv&qtYfk-}Cqy9>!u3r(kU(kD@x&7kRF20X5(lw_bIvd1;k4j{~4N<%L5imLKSZ5ohYhNo$FQJ|bI2Rf>tRx3*N;h=GhXuXkuMUf#XuYmQtDBv(Nez!K>mSNbZx&MWrr_e^-#5w6+YdK)F3qcmENcn1_N0*(hFw&$jK#Zwv16W&uJrqqwC4u<E?bNH>tsI+-CAq_TE%<bD(&dDI+(J^q7t3mRJ7FB5rt&{GX|KIcGqzk$puv*@gw!<6^)U`VTX+|O`;aQ1*@f1tw$Xv^fP2So_I1vr5Glh=yA|sYu`lX{PV3*-BW|@+l<N2zz%MpBYqbgP!TW0dOHelmniu#Xej9{DaIS_H>Prr>y8}E|i3|Ey=X@k?8k=Nd}dydqFA|;>QR;3+mM3rc|;8LWxC+CLXk4oDm=OR@YU0*6~BU@c^jw#ajFacNU?BSCKe{$X+Kw-_81nu1yncZcwjlcEm%$ELnr+zLKvM}MJ>CzRyF{krd|26lutLL<3)2oI7iJdtwhF$>KnvB`nO}|ei=!CYIdMc9~Gx22z-KAyXvLEXfgf@*qLLp8?iVgAOc{R+$EV@UnJ%tL;NpI_@wQ-AL%V&~~yH$S&ufKD#m}|qlH4DZZ?utQL&M^qEYv&j<0!~2saUDp>x94DUO?O`32x|MVWid1sGEi`ei$y~?@C8!4w}Ir<EaSil*a48?CtLK)V0R$r7N?nDWFOkcoT$^P!2E{xaT``_4A>15_{AQB%2%<CSxw@_jb@}QcpU;Uho!W-k;OUQpL>zbtjAzu0JUr;aTHi9xkk8;BD%pp*bctpOp%ISBlwHBXjF`Qhx8iBSF+NUN20ACUULF2Zc!#WKlYrg<cBpS5mB1i2$ItnaC(F8EOSDc%tpIlDghCa!CZ6eHXgD5%TJE*Q3QrNbIm`_s46ekdw|BJXsLb6wVQ@&rvn^^oUvFWj5z~q^oZT4anr=P_*@POusATndZrvk(Ai?Ud&1W%1L7$klhu)lt2Bel3aBIvSn#m&ES+*+V|DV<<!{09XM~@39!=WsHR5{)RN;e}d@?LH0+w2mwy9EEyC)?w<`EV#sSpfA*-{Kv7n<4C4g?Hb!M;6Z7V2bkedj)7G_=Iajq+_ybttCqAc_L%ISnjK%OoE$t749Y$T)TUtY@mn6VrwyiBPROH^INyD3lO#kjQ6NtZwzGMBK*Q+GKuN9g(}2V;IdJ_>_f9X1X}14q(GiPr(=kDfR`7J;NeJr-8rhUzAar;-j<Hk-3yiv1Ye44bkI~{c}>-M2`dOSwc}$zsV$;nh36;moIF(vb?kyM_VrcvI4A<{U;|k-=yUxJMtc%yJ*D3iie!kT>D_M-or(-DhsWKqb%a2I9g3b<YU++>VG+AQnZI>Tb!!b8Htq;#bE9E@j3s-H^m4$Qbyzo0lXfnXH|Bt@@k!efT>!{;!wd^1z6?JdMV;%8}7B|J&NotZ;q=v_m%!niosb_(orcgCkP?gK<(RXOt758+`OuVK-!6v#wty*t`Ri!@!0f(=6>3%XqROV?QhYelSE;kqv<_d4c%LJdeb8xFD`=BEUR%BF6S^Vm=iUcKkN~VqYy!nf&7-oJ@B}4ZSt~Y@KoOTnr|ZOoVV&xXQC_*flT#i21fX}mIy#oc)2~VbCA_EOP9j2%6t!7DYBtRgQrzhV;dvtsNy2Nb7+QH`&=r;P(7OELimpw#=U4XerVhw*6H^?+2|Kb5XwG$vYBYO8s5MR)qxP)^xKW-uDsd|>X0A^^?cUkvGIoD&gT;5R-D3GE#pjh(Hy5n_GPX)tp#n*`T8gu^p}g1_Q)sOrrEo5=IiZ~ZT@XF7N2b{TfSia57#+-vhPfG%bMDTPc}CWgT6JVeD-jPmF*r57@0&c-+A8s&Y@o*yc)cAiZ(4pR^+JRlRa~ionhs;%}2h6z{dqkHRm?m>M&G%+jID2%gMlh6TPu9yKu|G{xxLl@X0<(yDC^@e*0wSf3O2Xo=**<nB!oXQjWSu3xa67Cnj5lPd4`o6Se^ta~t3-<vLl?p}2GAN>C{?=RAC}Nrn-oIPlkou&h?KuBjsQa943PW?R#18(%v+_N5H=DK2H+UaC_@P)N22Zn&jchB9ZwpgKkc4gk#=CZmCC_+-;TI1gm7t@&gt<HWk%C1<?}*-eIw>DMWr?9?^zEM=@g*O8l7((GmUWKX$c&KZf8bhngKI+4)~hwF1Gs{=rs?Mg0CuK3mkeDW^r>xfK?$f&)$BlehQ4AvyDXD|H9NtyFY$!CX~Zun#)UzG)W$F(1EpG0O;!NdgLsvv9urU#wL^bu#qg_L@_RHTa0N$zzHS>MsJWNBbrp@CF$oO#0Ssaf(cTFGWd4)jY*#+^icDZz5^vG-^|JKp-RXKEDOR?)aE!zVi*_x%0uq=Yv+m1W9X8h9qxkAF<Oz)?ga^w8}h#bS!dles~;Z@*Q=pH-7twQXp-a6{o)n85iXG<3+1RT$&3-+pE;Q(6}ZeC55VZVQ%pr8&ni1}qhqZkb_|Y@@gwKH1ct8L?*Be~dWNId=MS4;7xv5a|vNzxJ6K^gO29F|s+S9_82!uUFkmLZGfs+Z204%W^JbT_GgIwiE|f_M7?A^IVYKSl%Ba+>(!Q=|pr=FGTz3H;7=#W*7#n&GiqPWO~+CtXwt#A!aXNfi74Fr@thHL<watmT}0lRq-nKx^g-Q`{{WB;XsMD8u|hm_!!pvMj+%UwWJo~115_6c~7ak-#((CG$UdY@-44-=H@dOyUbHAuFBj|P1x5gjMX_yeY%m032C!k%qJdKO<d4#6m`zjv%v>rVWtXLXQajBv|kzqm^shIDib1MGj7=;<OYOawP&JjCU>zkIZ^Tr8kDbPMBRzlukx-@vbkNC--3h+{RLUVBTSZ;T(Ujer)xnXVO4F=z;R{JjJFIak9a@&sM6BU2$&}7Oz+nOBBDsRi7z~c;ADIAUCGeQ1ot3FjBKPcBM`#h_{DnXeV7Ubq(&Yq$_Wzb$UG9B)rx_Ibc@Ipl*>MmqnO#dJ~?hD_l7oQG1gPAq8d0izcU??I2KR)_-OF6W&S-+BmLQ+ikSUvlD%N;NE?^?u9GdK4mJmKjGQqS{e%JX6zN51#62~Op6d+#Gg7FIvG9DAY^O0_+J>vxqSOz0c2-ie4lZd7+5^T%8exWJgkt5c5wh9yWIU>>Y{%lhtB9`=S{oOQna~XD=*H7<78AmoKtX=Q%34d$dbY9}lp!IYd+;@|{pMWA@fm61@+@T7!K7|24ruVPkFw{SBj|lA$km>hlW~|z<q|VQ#9A)_h{ewv7tC1zHVR5G2X{$JuZ$wm_rr}xsE9AALU||8aW&OLv4y7e0!sxiADVSZMivZRv;^ua4{(i>&?pNC&~2~ukL@YNZ$_0@U{KoXcsq|xJ7p9i8@xaWd)&m40-s4Xw9D$>bIJ|hS%w=0UZx?-wGD31sI@6dMVF<lL)6N#e++^c0>Am#BiihY4EZ+6o>ISa(M?uE?T!}ntg)+Aa~yA;zY6^M<f7z%`RjlB^n;J>_30Pi{QWOJ{owh<FTeWkx1WA+y*~Z$&;RU4|K;;v{rJZ}`pM@%`Qcyv$&Wt&*Y(p6{@15}_~svf{^<vw{{HKK{Q5Uv{qmdt`Ss5~|K^)teg4_6fAy>1{r0Qh{`xoHeg5{Bzx(d<cfb4FUwrkOU;X+Yzxmnc@4or%*Pp-r#W&+me)ZLN|M0ip{Py#IUq8J*{p9lx|LSl0f<O7;Uw{7TkAL)sKNbG|JiZsh!R7sNeSh5EANTji<Nfh`f4trwpThmM^zX;V_5E>sf85_6kN3y({qcH#{P2nT#rfqI$CqF1Uw*ND`NjI>7t5Dl%<o@J?~h;p`^#VW@-M!8iZ7q@%NP0bRmZpSyeZH4H(&kJ=kI>@)i1yP^n-c&xBvJ1zw$i33^f#IOZBt7;tlY#m*@wLI$9xuSC@PX=$AHaep7m>^j8*1f!77bZ`%N!>5eDFOZcbL5Ba^t4UCsXx(2u_>aqt)FYCIbp|Z8GK4EEkHFW2VJygw_Ek7m5a1x2t*fLz4vK-ll&mT-Cf&#o>?5x|!Wl*MlTrs`=na5Cgi6U9F)DW?ws=*kCn?GyY*<Md^NiVovgV|az+Y)c2pg#dt#sZz?vvU>u_>MX|#EQIf4QWjZmcanJk)Wqi^vnWnf8>S|im2j@(g8NIf>a~mw*O{V{P@RhNAL98Z~tF!{o8M!m!8OC<AL$?H-wYj*r;X)!}le6%g6pN|MvMhzu%bumoM;_fBeTk{ruxU{j=vwd^n(9Px<mXUia%cHecsU|NESE&nNq9pULK(UjOEQZG`_He((7y|LF4%KmA~NKb9Z<n}_0Y+`oSyKmEhcfA&Yu;Wkcz=Px|n%=6nn{G0c0Kb4lh|NPb;{^d`8^!bne)Y11G9g`#M(_ei4&tG24@_%?Oe=#|YKNb&sEu@{k?y?sZpRZy9x8X)drgmrzU+nnKL_Eg*ws{tEG8pgSc%ct36fE6acK7;lXOl`G(N4K<Ol=oDi8UEJ)XiKi0Xpaz8Hy<lq%dR4m>|GN9rH_s{2rAgwHSOp>Y2mu2(O+aCEq;74uY1r7^EI^LTibcFYGS-kl8>1g73mD^6nNZ%Gj%-r&@o1kFId7k8TNld6`$xDe7CF$)^C1a28}d1B7D*D`C+yL+n2b$=u&UL>yq~U|aB7iqri74C3`a9le8pcv&I0B5AK7Q{kHgUx1D?ZpW~sPHa=^F@g!oM11x$oXN}NhEe1|CpOlk?sHvTCG$HQ@8!!7p`vdo1pv=5dO(Uv+{-1gXLV*ufvhoyMu_=JX1$bfF})bCJ-zJJg}4r91E*)KNz;j~sck~m(O5`l{~%?=FnbY(qQEu=42Ctg1u%&7(IPVtQsrW_3ai`=4`D`R$|MPTfHhs`^2(f*94_Y4Q5eolt-@L;-USpv`7eU%C~q%fC-foYzMo`nl+07%BT2&*Ap+r1EOQaIY-B4vOT$5mdkV4(Q$TNh7q)P|aCWXdZ!ku&y_^&uv%UGj+k=FgL_`GjRV;hn#Lt~LkI?Ej8oT8~j#+ST<C+}q6Nq`w!oi2W8YzcBa<uB_h$Aq3_Q#x!+Pst!cF^)K54ah}JU_z=y07hzw+;?n8mtp1n5!3_#mnYtg)H68<2x~K@+D=SoU^3;^`f$y^RI-8#Kd_vlWBqRb%OzGb<T7SEfE3oLo<wK?)#VLsa7G#gAY$bsSmlq5kO@J8(n3up3Geh1I<}jKBs_3z%r-FJx7xSlR}VxN)lfp8v`P}=;#8>*2ZAZSqa#*%kpkv+HEvwyyhy8a{mr#C`k$H>jRHA(i`1EjmPsly$FW}7-S3!^}=DSvu)H|rZm)fMEf=EGL;49(-lR^Kc{ir5d83i2=GF(d(H<xi3uLA2{&a}p%Z%xDybDKz4evF4gkqR#|qc?uX7S)WmvW`guY&{`PhDqUJ4=MmY{^$p&>Dl2Qe<Ljx*VU2Tt_O^Hv(@k?4b?zNvV+t>;Wo<k}RMm1ig+9_W>E_t|**7LxRQhq&hm5e{dWZO;$zY7#P(B0v(oCAq6%&1q{*?W`pP>S#0~ag#819YLkHOsjB6oIh^IiD|CpPo-OaT$yfux$_WdTd#9D8$>YAdS8zC!kZHuQ+v*4#7GtOcJMT}xmGg`Z;=28|CAYZ$nso@b1wV3c+`bl%~*rw9T2|5AoIH0sl@$&ooy~Fh)^6BOc~r+TQ}E$p$aiT@2&9O*Kw!MXK5oPmEu@qaKF&Tp5tPhhHRqP(K$sf&el=HU!mF8QJ$K`)nw+5hzxI9<Faxc#KPXou*%wc9&8V)kz}BOP@yT2vPl3)cJ|i8W~#&S&U`mE<5MdPzQ5c2$|92@@?~DkxG&$y6*qn@j0T(`a_5CX#ZN&wKC}VPpIOcr<CI#7wAd+3@ec$mVnJ*<shWgf5T0Mi1U%=_Oztr!+QZl4;ky_12n?(i&aI6ugy4VzF!LQ=_OnQGvnTHdI%2Lf&KrD_^F;>`Ov&hLj}`LD>F!D{PzizH?@3`drHy#G(ENPq&?Yf6a1Wz@qzp4YiV-^)JjtB-EP-mxy>_Fm+M<)~F`QgbYzXUUr-lRhk1pfOJw2k&7h<(F|J`CE6e?T?h$qS{Pulnr)9+&`E6Lz%i3EO!EsWdm3Q$TbbSCf0dkWyYb+*xIHv7|D${A)_)BSy9ANgvFnzVi-DZmJSW#RqY{I%TB#=OX3--aQM+3K!+C@c(Kd{rB48_75Z5&JumL2c5%VH`7Ouyi+Jsn}6DmL*7Y2};aN3ko{L%E(kU3k|Gl_f1sL<#|2M!|fINQ^pBFPDTs^!<x@8-#+lwD8a!2AC1{E5<NO#6zNxhKSF*P-dp60>D+R2P0P9UO=18tH)MKR1kyCtE5)Tjc-ht}&;3ZXcXJ`9PR=c3?_r#ExTai+8!CK;PCYdQRp&k;!F+iE$>B#=e3weKCA{Q7ErH$lU%9#55o>kK)6@ekyaikfkVE@SU8Oi?nvtyaOj6NvI_F}^S{w7=Tx|KC;PT;|>cJO?x3ff85H2x>wI^#@|GXm_MZ&_02F~`YPmW9G+DW=R$4On^w+M@qwL?DZSl9XRMw~}g*gTWh>`U}O!m^Q_4T(Lg3}J{<LM<NqVt;aIH&#WhMZ=s8o6xqj5BNcFe4B9{h7e1px7i~U%EDX6QQo}oIU;Sh(FktC7yYSvRh%&e;fKV5YsOC^-}efh)5vIyPn@Wg=AzF_!7IbV{4ddlaMtYxM;(m`CiR5ac{g}XT1M1oU6cvzbDe;~nfz-Em+1I&0vx8#X#f%$i!y1Z&g$)1{SNRBLZ!aua!Hjv*Z$=ea*zHjN1M?<?I}!NYvhAFz4n%2FA`+#G=4wcZ*2CCa9(|PQp;Dq85tA2a%R<V-L-zKb)KI}XNG;fRIH_8scsibMhA~SxW-`UM==J!TeVIJ_3zW@XZ7*4G_QV#m#(Wp?Ks=Px@qz4RKvUQ;Bn=|xO;lrGGWoqxeYZdYdu}rg->T^5=o}m5QENRkaAxL?!;Kzl;yhFydf_Ii=zYGb{=UZ@B$pNr+9Q7W3CQ=JO&c7h|w0QUPX4(a~}bRtPqdUyIf^bon)A6e|a1GNrZ|ebre86k2qC1pvTzP7G-*Q_J_3xRl<yaklTxNLTj~sL;k0vrxj0RAg?uD)w7fYYDkJ?qro@C4Um!cS{kZWLVij@sm#l-Y1o7<sjo|)v5cpxj<p=&Ey5Kwoz*L=X)Y*5SNQzi)9C&4>(gKSd05Q+n%*5>&lms*I-HL&LhZ*LDLC<C^D*;Z<6Rc$7^l@t%=gv7xBG*8fH9p)(c0Ed^$O&B6b4#oMeXQ3U*q;YM3L;x2>hzVlz`jkrAj)etjT31M@aOdrLU@+;^v|so>L?h<vwL?F#K}Cys=ZS`FIz2U|v+du2`Z=Jbf!;ieTfd%9jrc!mxXm;0P7c;b*tf&@84h6PG2GkpQbSAV-t`0kk*U%C|tK;rpOExQ$=KTbt8gd4aCM<^5Ea@qRF5GW-0n!npX2Gd`EBplpZNd=0-Bc_-r?tzqA5PJ%3DiXAD?@oafqkts69beFFk`<g<UoikgMvIrC_SCro%DW-+nI}80O8tjYid6nhsS(tlc`m(O~6lU|#XG#})?r7T-_Ld95^CSgcl^IFtn8ire4th>y=lupJUaN<}>VsDw?zXvHDya2!)QG*-l8*Wc(_qdJh0>sIZ*d!*Q(SYG@i<vE`~3F`CV5Wd8aLMXF^^vvdp;#ut!J$Vaalf^FD9mVwOp(WyHu6<X#M4)(sk&fO^zHlDA4liepV|&2P?RzbbtSV+vpOXAKbHbG@F72?0(oeua98<-y^+#bNxQ<`>%ej?R;-=lVKe88vV2U^+kzy6`XLzHrX0|-y_Bg-i005-r}^!Zo2^l3Lk|-?>`0T)D0}gXR4v~=JwKcNsgOM`L8_(evF_j<*p{GSnI>5<<25B2T`Q`BhyuH=Q5B!hHE#6l5H%)ZA|GqVwN~i?cxnh7zd?=9K-L5@&+!8jN=SmlM-kb(X5bupMq;0DA@Eqikb<7?9vKl(lhtWup8q!G}AF^?xLe<lsdVNXJ*XG@ub}iZ^Lu$neB7tMG?aFj@mLuq4XhUdB+>;GfpMpZEoe-CdJSLVVx%bSm7U5TSpz276agp!;;4v_GD*#gTaOfmZtv=h7uVTY&*wj!3TW5F4pc#dzVSVG@=D0{yDOe19GMvz#yXzE!;kyUPl%$do%hM>!m69hb&ie=1_KHmaK1Mpo7pvS<C5ZoRL#HXn%Fd6Ku+b8H0Hq`Wf*l+7$l`zj~_?R*De8HA62CXG$?fxBYCh;S-uE&9l@x$rGPOBwNUbr!2FPL5uyp-;KCQdOvLWnMa=dJ!Z2rW9zO)1HP$qmCMb2#3IRmYR$-Ld3&u**u>9kAJ1zYs|^NHmSRk_b#NMNBq1+a5^Fnak*VuhjKG0*F$(nsE<X|r^39&cyQiQ{#o_G0v^dAYGuKmP)Da=^U^A(Nv_!zxJ#-pqx(wP56pFnBaxOwtGlGo2F+kMktm#f!IaWIVRwrqJ*4{rt#mZKxu<N-LAzzW>Z0T!vekhn|lx8{hEK$$c6qP?ap4T`e5eL?s{Mrl_F(!h+hEfYdBq^)-4+nhf8Xw8(+Dln7o`_r9SoN(46Mcj9Jc@(q9J?R&DI$YObIWgE23EYUBm9JI>yhE@-C<)I%&KaBW#%;Q84c5`P_F(GQ{^`u>wblBZJpX*$})@Sj5I<beAcp3nQHC^tA^<6I0h86G#DC-ni6%12Bl}7>STd#`lg2B40DcAA+5IBbG!EwA0?$Ek0fg1eK(><xO12OrwqqyZN4ofNWV8KoV!#*wdPb@<}r#5l;JS9EoCBgazhn?BXiY2#%cFFM3)l0vR!Xp=hLVx{od&qQ4&(ZjtA9Iox>$4*94#N5W<YKl(9KB%vvA;(<1EuQNE&-J9f`->kLgO+(+eRxOZJ6uA8-ZfK*S2LmfAjzQ3~XdO~t(QSqwp==zSnBta@~uQw!s_OuKSGS|{N{4?p1M_Wn5gMrl1JC`W<{8?)^yXj>bY9RB$ELda5b{<G$-ibhR?K%r*yvIZ8M9$dL-@H?;9TnoXiF%jFl@o7prLn`P{e=bvJxi=xJ6-baxie&6D`NP?en5TGF4h1b{|D)r4qib79|{NqNpHl(dn_Xpq==LAU5uX<N`v9&v%CqcI-BwRiUB@?mFOnc<z2(8#&Ys95x({T%}u#6XVs5@H5}}PFm2<Wf7g>AcN4hbIC5ouHDc9v%8RK47=}C*=LQ9kkby?dh3pj|#vOCLNB!~adljkP046=Z(>u0IMc!-3Fr_&*GZKyusXLL8?}R~J{=xOEmI~t<9rQVddcXlH#c32}9P&FoTjkV{W+!Hp$$iHqA;RD}qen6=@kF+ib2${PNro+WX~B6CB=`4mG>%-$a*$A95jB;>lVdSlSvSVDzt}cD8@}&%PGG44*?5>$#<2vy0-n~l>yRrK`JD!3EFpTB9{HM-;Y>z+(6=;=Te?RF=5R*n9ZPmT3dSC(f54wCv;;-u5T<^Il-JLYhVP?0qjosEO}L$ne}5-M9LA3u-t`zd=R>-VF8U|m@1g;98166TZV9R&Km=Tpvd&`5a!56rQT8n67V}^!OQsl>RoMqVOL#9~@+??u!tyN_ibdv8D5MF#u>?3;q#+?TLNOGFpmE{5D-ikwE|9S8<uf!<eVQBmLM+wlWbMy$px8VN<FnX;x{*z8dE+l7kP~iwzh6hWrxOr|M?GASU`6N)c5HM2k(}Q5A3arRsv=to$C)#-DE8^furb~E-Ixy*{~mcNYy1QLXudTHggYv<48j`%Q#C@qz7L(Z*#I32`6-O%rB4rXSs3y^HO8nyHj~Qr)p|k^yDPmeK&C*Qv!pwcmhJludFF(T=cNT5IVEZ;IxD3H<puz1+XFt%O2jcv-AeA|T9TQ<$dMi4tIv<#V<JM^fXtcir%}X^H2RS<y}rjG%TOjU$vve*qs?r&^(@0xFNdtIyCrqHay+5g4iT#a;&i*4`mnEgcFFfUZPHNGoW0yaW#qa?y`dNx_Bb2~&-V@3ACDnKaRO5UubQ2yO)F*Ev26b3xWwH6dhMgnTb-s$|K{>N(h17T<1y+m;Qo$vE;MHu3nX@RdQ`ZVdIP!Ra^%TmlQ&{ymCN}$X2-JAC^cSdnng5TS`!521@?NGgv}{Vr%dU;-<tE7zF74nX&GRy916-1#yVCxa?f-9zm)H=ae<*P)3?NJ=Xk|)y|vUP;iWHR?fF%xH?JkarZ$YMmR{_fsOWVr*(U3Vd%M)lJ-Q<iJ}ckRHBBCxfm-~Tiy(Kb;NJrR!i}GAY7e-ayLUS&ugbV{h*l8EbNn#mlo#o%#eznhN$cE@ZWhTljg+|OEv=ceS6kxs43wM|1oNvq_;U*r-2iUun7dA;-3J`qXPGXo3Yxv#{0S_oq+dm1?EPNxtirBvM9urw0Y#ZLI_?+;KgSZlyZq~?G~6TAXE$&-P8ddhuk9b6JK9vOgLaStS4afxth#!MjphPWds$TcY`7Vd<ME5aTiD8dHP$(za^87FGJ+dagUHf}YO~m(odpK^$*d-)TL#$2TppQ~g~nsa_9>Gy`is=r&&#`|set<Q#>;cKw15g;I%8Iyc_O^bk)tt4rAJtKWwUx;-*4aRpz0M?s<OC6TBN${sH$dR>OvEuecU4P!E!z7j~%~E=%`3w^sbR2AdjWkKpSCmcR8+JJNS$d%8S}>wuqc(9Cz67meg{Om85ICQ^^=a+u3_Av=d>pE7ek6lkaR)$$NWl?aJA@%1SaT(9Or(r%@GH5MzEN)BM-nxp)%p!OgX3q^5Uip|a2$j2uAJ1}AIITVU9uQjs(cx6b%|9!wN-f{fX>0Eamr<Td1iCy`F6@4C%yw*E?5B`;_$l)Xp_0^ihCcZoPRTG=)A^ZG|S*03Lw{VGqM=fE)v*^Ln{k!q>d$uR`qOv^Z&MEgznk2pwkC-l30KTT714Qp`+#lAh?$I}RXuQwOk_G&aQ<=`6O+4JC*56_v6{PH=^Xz-4^KWV#SH?X9bWq^0{Y~!D?Hc=o{@EFWel1$S;LY-KzW`j*4oyoZrAItZe={I1Sg!5nU(}3@BV>KP3yIF>MsK%c{JlvL4_uX0tK;eu;0|Xgu{SKtD5t8r6W3I4-T!s!3_Qak$QZ2_QV$*VG1z_@>kNEf6+7EsjTMfJN=K^)osjbaqGH)G$!8CQtz?@Ay%qyWG%BBR0_ek3-z~rnlSqp5dLg!2k6p?h(ymRBTQhr|vfG+D!z0rO&&^FJ`ySju7z<L5Jlfph{K34NKG=MdN(`co6tbMO1-DQ4E(dc))dgLl&>8<?53_q`i6S~YX=mB#gIq~6twyOkX<aN}E3;~&rN(0@ucjde{WjI){S;jfK9nNPduy6a2XHWUmlwao6OTh@Qk!BQBBVO8oU;6nRXZ6gVMuyIvHYqc6WiT`17hdR>?t7ddSMjU{io*bZ$+`GSBmffLdYmr1@m30suiai!kfXyV;vxBCGi^yB(M0w7U~pFlJ2wy73Pg*)d|$&D3F6>D(SjWSVe|=Uf6V;IOXs7sIq>uw^k0hWk)u6gBIFmcr3a$qc`OQm)&KXp#D5t~EZ-YOe9Zshl;U4aES{$7>;Li9&wl&)yKle#nrdgsq8#d)>&|)2fAH@q|DRr;e)jcme*4Yeee?CtKmYFAZ@>P{=fC~+@BZ=UpZi?TXZiR4<PZM+C;ksV%isO-*IzxKW%^I$)trg_v|;l<|MUL_DW#AA"

# Conservative Higham IEEE-754 safety factors (u = 2^-53 ~ 1.11e-16; inner dim <= 300
# gives worst-case rounding error < 5e-14, so 1e-11 has > 200x safety margin).
ERR_F = 1e-11
ERR_ENV = 1e-11


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def _decode(b85_str):
    return json.loads(zlib.decompress(base64.b85decode(b85_str.encode("ascii"))).decode("utf-8"))


# =============================================================================
# PART 1: EXACT LOWER BOUND VERIFIER (ALL 113 INFINITE-WIDTH BLOCKS)
# =============================================================================
def verify_lower(q):
    t0 = time.perf_counter()
    D = 10**22
    S = D**6
    M_LAW = 2 * D**2
    HALF_D1 = D // 2
    HALF_D3 = D**3 // 2
    HALF_D5 = D**5 // 2

    g_al = q["ALIEN_LOWER_GAUGE"]
    D_A = int(g_al["D_A"])
    OFFS_A = [int(v) for v in g_al["OFFS_A"]]
    D_B = int(g_al["D_B"])
    OFFS_B = [int(v) for v in g_al["OFFS_B"]]
    A_int = {tuple(int(x) for x in k.split(",")): v for k, v in g_al["A"].items()}
    B_int = {tuple(int(x) for x in k.split(",")): v for k, v in g_al["B"].items()}
    rim_raw_int = [int(v) for v in g_al["rim_raw"]]
    rim_pp_int = [int(v) for v in g_al["rim_pp"]]
    tol = int(g_al["tol"])

    DEPTH = int(q["DEPTH"])
    SITE = [int(v) for v in q["SITE"]]
    Y_INDEX = [int(v) for v in q["Y_INDEX"]]
    Z_INDEX = [int(v) for v in q["Z_INDEX"]]
    SCALAR = [int(v) for v in q["SCALAR"]]
    CROSS = [int(v) for v in q["CROSS"]]
    AUX = [int(v) for v in q["AUX"]]
    SHIFT = [int(v) for v in q["SHIFT"]]
    SITE_CORR = [[int(v) for v in row] for row in q["SITE_CORRECTION"]]
    Y_COEFF = [[int(v) for v in row] for row in q["Y"]]
    Z_COEFF = [[int(v) for v in row] for row in q["Z"]]

    # --- [1/4] Exact integer parameter, cone, and attachment checks ---
    require(len(SCALAR) == 10 and len(AUX) == 10 and len(CROSS) == 19, "lag data")
    require(SCALAR[0] + 2 * sum(SCALAR[1:]) == D and min(SCALAR) > 0, "scalar law")
    require(CROSS[0] == 0 and CROSS[-1] == 0 and AUX[-1] == 0, "extreme lags")
    require(len(SHIFT) == 9 and DEPTH == 1, "support")
    require(abs(sum(CROSS)) <= D, "blank auxiliary coefficient")
    require(all(a == sorted(set(a)) for a in (SITE, Y_INDEX, Z_INDEX)), "coordinates")
    require(all(-6 <= i <= 11 for i in SITE), "site support")
    require(all(-8 <= i <= 13 for i in Y_INDEX + Z_INDEX), "skew support")

    # Build symmetric site-correction maps and convolution taps
    def symmetric(matrix, coords):
        rows = {i: {} for i in coords}
        for (i, j), v in zip(it.combinations_with_replacement(coords, 2), matrix, strict=True):
            rows[i][j] = rows[j][i] = v
        return rows

    BLOCK = [symmetric(c, SITE) for c in SITE_CORR]
    nS = len(SITE)
    K_mat_ex = []
    for mm in (0, 1):
        km = [[BLOCK[mm][SITE[r]][SITE[c]] for c in range(nS)] for r in range(nS)]
        K_mat_ex.append(km)

    TAPS = ([], [])
    for j in range(-9, 10):
        kernel = ((SCALAR[abs(j)], CROSS[9 + j]), (CROSS[9 - j], AUX[abs(j)]))
        for a_i, row in enumerate(kernel):
            for b_i, v in enumerate(row):
                if v:
                    TAPS[a_i].append((2 * j + b_i - a_i, v))

    def blank(i):
        return int(i % 2 == 0)

    def atom(x, tag):
        def f(i):
            return tag * int(i // 2 == x) if i % 2 else int(i // 2 >= x)
        return f

    def convolve(f):
        @lru_cache(None)
        def g(i):
            return sum(w * f(i + k) for k, w in TAPS[i % 2])
        return g

    def site(f, h, m):
        rows = BLOCK[m]
        def g(i):
            t = i - 2 * h
            v = D * f(i) if t >= 0 and not t % 2 else 0
            if t in rows:
                v += sum(w * f(2 * h + j) for j, w in rows[t].items())
            return v
        return g

    TAGS = (-1, 1)
    for tag in TAGS:
        p = convolve(atom(0, tag))
        jumps = [p(2 * i) - p(2 * i - 2) for i in range(-9, 10)]
        require(min(jumps) >= 0 and sum(jumps) == D, "scalar inputs")
    pe = convolve(blank)
    for m in (0, 1):
        ge = site(pe, 0, m)
        for x, tag in it.product(range(-13, 17), TAGS):
            p = convolve(atom(x, tag))
            g = site(p, 0, m)
            for t in range(-3, 7):
                require(g(2 * t) - g(2 * t - 2) >= abs(g(2 * t + 1)), "cone")
            require(sum((D**2 * blank(i) - ge(i)) * p(i) for i in range(-6, 12)) >= 0, "attachment")

    # Exact rational readout (optimal (L, B, s) satisfying every literal proof.py condition)
    var_q = Q(2 * sum(k * k * s for k, s in enumerate(SCALAR)), D)
    pp_sum = sum((k + 1) * p for k, p in enumerate(rim_pp_int))
    rate_q = Q(sum((k + 1) * a for k, a in enumerate(SHIFT)) + pp_sum, D)

    def eval_L_s(L_cand):
        W_c = 2 * L_cand + 1
        num_c = W_c * var_q.numerator
        den_c = var_q.denominator
        B_c = math.isqrt((num_c + den_c - 1) // den_c) + 21
        if L_cand == 3 * 10**20:
            B_c = max(33 * 10**9, B_c)
        r_c = rate_q + Q(tol * (W_c + 1), 4 * S)
        s_den = max(10**4, int(round((L_cand / (100.0 * float(r_c))) ** 0.5)))
        s_c = Q(1, s_den)
        if not (r_c > 0 and 0 <= tol <= S and 20 < B_c < L_cand and 0 < s_c < 1
                and (B_c - 20) ** 2 >= W_c * var_q and 27**50 > 8 * L_cand * 10**50):
            return None
        return (1 - s_c / 2) * (1 - Q(B_c, L_cand)) / r_c - Q(50, L_cand) / s_c

    if tol <= 10**105:
        lo_q = eval_L_s(3 * 10**20)
    else:
        ratio = float(S) / float(tol)
        c1 = math.sqrt(2.0 * float(var_q)) + math.sqrt(100.0 * float(rate_q))
        L_star = (c1 * float(rate_q) * ratio) ** (2.0 / 3.0)
        lo_q = None
        for mult in (0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 3.0):
            L_c = min(3 * 10**20, max(10**10, int(round(L_star * mult))))
            cand = eval_L_s(L_c)
            if cand is not None and (lo_q is None or cand > lo_q):
                lo_q = cand
    require(lo_q is not None, "lower readout failed")
    print(f"[LOWER] [1/4] Exact integer cone + attachment PASSED ({time.perf_counter()-t0:.2f}s) | rate={float(rate_q):.12f}, lo={float(lo_q):.12f}", file=sys.stderr, flush=True)

    # --- [2/4] Exact integer laws (110 far, 156 near, 110 high) ---
    @lru_cache(None)
    def input_p(x, tag):
        return convolve(atom(x, tag))

    @lru_cache(None)
    def stored(x, tag, mask):
        b = lru_cache(None)(site(input_p(x, tag), 0, mask))
        return b, convolve(b)

    far_laws = []
    for t in range(-12, 16):
        for m in range(1 if t == 15 else 2):
            for a in (-1, 1):
                g = stored(t, a, m)[0]
                v = [g(2 * i) - g(2 * i - 2) + sgn * g(2 * i + 1) for i in range(-3, 25) for sgn in (-1, 1)]
                require(min(v) >= 0 and sum(v) == M_LAW, "far law")
                far_laws.append(v)
    require(len(far_laws) == 110, "far law count")

    near_tpls = []
    for tv in range(-18, 21):
        for mm in (0, 1):
            for tag in (-1, 1):
                g, _ = stored(tv, tag, mm)
                w66 = []
                for i in range(-3, 30):
                    dg = g(2 * i) - g(2 * i - 2)
                    ag = g(2 * i + 1)
                    w0 = dg - ag
                    w1 = dg + ag
                    require(w0 >= 0 and w1 >= 0, "near law")
                    w66.append(w0)
                    w66.append(w1)
                require(sum(w66) == M_LAW, "near sum")
                near_tpls.append((tv, mm, tag, w66))

    high_laws = []
    for x_out in range(-11, 44):
        for tag in (-1, 1):
            p = input_p(x_out, tag)
            w184 = [0] * 184
            tot = 0
            for t in range(-58, 34):
                dg = p(2 * t) - p(2 * t - 2)
                require(dg >= 0, "high law")
                c_idx = 2 * (t + 58)
                w184[c_idx] = D * dg
                w184[c_idx + 1] = D * dg
                tot += 2 * D * dg
            for t in range(34, x_out + 11):
                dg = p(2 * t) - p(2 * t - 2)
                require(dg >= 0, "high tail")
                tot += 2 * D * dg
            require(tot == M_LAW, "high sum")
            high_laws.append((x_out, tag, w184))

    tpl_by_m = {mm: [i for i, (_, m0, _, _) in enumerate(near_tpls) if m0 == mm] for mm in (0, 1)}
    inv_M = 1.0 / float(M_LAW)
    far_f = np.array([[v * inv_M for v in row] for row in far_laws], dtype=np.float64)
    high_f = np.array([[v * inv_M for v in w184] for _, _, w184 in high_laws], dtype=np.float64)
    near_exact_by_h = {}
    near_f_by_h = {}
    for h_nbr in range(-27 - D_A, D_A + 1):
        off = 2 * (h_nbr + 55)
        ex_list = []
        f_arr = np.zeros((len(near_tpls), 184), dtype=np.float64)
        for idx_t, (_, _, _, w66) in enumerate(near_tpls):
            w184 = [0] * 184
            for j, wv in enumerate(w66):
                if wv:
                    pos = off + j
                    if pos < 0:
                        w184[0] += wv
                    elif pos < 184:
                        w184[pos] += wv
            ex_list.append([(i, wv) for i, wv in enumerate(w184) if wv])
            f_arr[idx_t] = [wv * inv_M for wv in w184]
        near_exact_by_h[h_nbr] = ex_list
        near_f_by_h[h_nbr] = f_arr

    high_valid_h = {hc: [i for i, (xo, _, _) in enumerate(high_laws) if xo >= hc - D_A + 20] for hc in range(-27, 1)}
    high_sparse = [[(i, wv) for i, wv in enumerate(w184) if wv] for _, _, w184 in high_laws]
    print(f"[LOWER] [2/4] Exact integer 376 laws verified ({time.perf_counter()-t0:.2f}s)", file=sys.stderr, flush=True)

    # --- [3/4] Vectorized dense grids for fast sound Higham screening + exact int fallback ---
    INPUTS = [(x, a) for x in range(-58, 34) for a in TAGS]
    T_LO, T_HI = -80, 70
    N_COORD = 2 * (T_HI - T_LO)  # 300 coords: idx = c - 2*T_LO
    OFF_C = -2 * T_LO            # 160
    inv_D = 1.0 / float(D)
    inv_D2 = 1.0 / float(D**2)
    inv_D3 = 1.0 / float(D**3)

    # Precompute exact integer & float64 tables for atoms, P(atoms), G(h,m), PG(h,m)
    A_grid_ex = [[atom(*inp)(c) for c in range(2 * T_LO, 2 * T_HI)] for inp in INPUTS]
    PA_grid_ex = [[input_p(*inp)(c) for c in range(2 * T_LO, 2 * T_HI)] for inp in INPUTS]
    A_grid_f = np.array(A_grid_ex, dtype=np.float64)
    PA_grid_f = np.array(PA_grid_ex, dtype=np.float64) * inv_D

    # Skew matrices Y_mat[m], Z_mat[m]
    def build_skew_mat(entries, coords):
        nc = len(coords)
        mat = [[0] * nc for _ in range(nc)]
        for (r_i, c_i), v in zip(it.combinations(range(nc), 2), entries, strict=True):
            mat[r_i][c_i] = v
            mat[c_i][r_i] = -v
        return mat

    Y_mat_ex = [build_skew_mat(Y_COEFF[m], Y_INDEX) for m in (0, 1)]
    Z_mat_ex = [build_skew_mat(Z_COEFF[m], Z_INDEX) for m in (0, 1)]
    Y_mat_f = [np.array(m, dtype=np.float64) * inv_D for m in Y_mat_ex]
    Z_mat_f = [np.array(m, dtype=np.float64) * inv_D for m in Z_mat_ex]
    K_mat_f = [np.array(m, dtype=np.float64) * inv_D for m in K_mat_ex]

    @lru_cache(None)
    def moves(m, n, d, end):
        def occupied(mask, x):
            return x == 0 or x < -DEPTH or (x == -1 and mask == 0)
        def after(x):
            return (x if x > 0 else 0), int(DEPTH == 1 and x >= 2)
        horizontal, vertical = [], []
        for x in range(-DEPTH, max(1, d) + 1):
            if occupied(m, x):
                continue
            for u in (x - 1, x + 1):
                if occupied(m, u):
                    horizontal.append(after(x))
            if not end and occupied(n, x - d):
                vertical.append(after(x))
        return horizontal, vertical

    has_rim_raw = any(rim_raw_int)
    has_rim_pp = any(rim_pp_int)
    S_EFF = S * D if has_rim_pp else S
    MUL_B0 = D if has_rim_pp else 1
    MUL_RAW = D * D if has_rim_pp else D
    H_D1 = HALF_D1 * MUL_B0
    H_D3 = HALF_D3 * MUL_B0
    H_D5 = HALF_D5 * MUL_B0
    tol_eff = tol * MUL_B0
    TOL_1 = tol_eff * M_LAW
    TOL_2 = tol_eff * M_LAW * M_LAW
    tol_f = float(tol_eff) / float(S_EFF)

    # Precompute blank & P(blank) exact values
    b_blank_ex = [D**2 * blank(c) for c in range(2 * T_LO, 2 * T_HI)]
    pb_blank_fn = convolve(lambda i: D**2 * blank(i))
    pb_blank_ex = [pb_blank_fn(c) for c in range(2 * T_LO, 2 * T_HI)]
    b_blank_f = np.array(b_blank_ex, dtype=np.float64) * inv_D2
    pb_blank_f = np.array(pb_blank_ex, dtype=np.float64) * inv_D3

    # Translation-invariant exact & float G(h, m) and PG(h, m) cache (only x_rel = x - h matters!)
    G_cache_ex = {}
    PG_cache_ex = {}
    G_cache_f = {}
    PG_cache_f = {}
    G_rel_cache = {}

    REL_PAD = 30
    def get_G_PG_rel(x_rel, tag, m):
        rk = (x_rel, tag, m)
        if rk not in G_rel_cache:
            g_fn, pg_fn = stored(x_rel, tag, m)
            c0 = 2 * (T_LO - REL_PAD)
            c1 = 2 * (T_HI + REL_PAD)
            G_rel_cache[rk] = ([g_fn(c) for c in range(c0, c1)], [pg_fn(c) for c in range(c0, c1)])
        return G_rel_cache[rk]

    def get_G_PG(h, m):
        key = (h, m)
        if key not in G_cache_ex:
            if m < 0:
                G_cache_ex[key] = [b_blank_ex]
                PG_cache_ex[key] = [pb_blank_ex]
                G_cache_f[key] = b_blank_f[None, :]
                PG_cache_f[key] = pb_blank_f[None, :]
            else:
                g_rows = []
                pg_rows = []
                s0 = 2 * (REL_PAD - h)
                s1 = s0 + N_COORD
                for x, tag in INPUTS:
                    gv, pgv = get_G_PG_rel(x - h, tag, m)
                    g_rows.append(gv[s0:s1])
                    pg_rows.append(pgv[s0:s1])
                G_cache_ex[key] = g_rows
                PG_cache_ex[key] = pg_rows
                G_cache_f[key] = np.array(g_rows, dtype=np.float64) * inv_D2
                PG_cache_f[key] = np.array(pg_rows, dtype=np.float64) * inv_D3
        return G_cache_ex[key], PG_cache_ex[key], G_cache_f[key], PG_cache_f[key]

    # Translation-invariant U_shift and U_pp (computed once per x_rel = x - h in [-58..60]!)
    def apply_shift_fn(f, i):
        return sum(w * (f(i + 2 * k) - f(i - 2 * k)) for k, w in enumerate(SHIFT, 1))

    U_shift_rel = {}
    U_shift_cache = {}
    U_pp_rel = {}
    U_pp_cache = {}

    def get_U_shift_rel(x_rel, tag, m):
        rk = (x_rel, tag, m)
        if rk not in U_shift_rel:
            p_fn = input_p(x_rel, tag)
            g_fn, _ = stored(x_rel, tag, m)
            up_vals = {c: apply_shift_fn(p_fn, c) for c in range(-24, 30)}
            rows_m = BLOCK[m]
            out = []
            for c in range(-24, 30):
                ku = D * up_vals[c] if (c >= 0 and c % 2 == 0) else 0
                if c in rows_m:
                    ku += sum(w * up_vals[j] for j, w in rows_m[c].items())
                out.append(ku - apply_shift_fn(g_fn, c))
            U_shift_rel[rk] = out
        return U_shift_rel[rk]

    def get_U_shift(h, m):
        key = (h, m)
        if key not in U_shift_cache:
            c_lo, c_hi = 2 * (h - 12), 2 * (h + 15)
            rows_ex = [get_U_shift_rel(x - h, tag, m) for x, tag in INPUTS]
            rows_f = np.array(rows_ex, dtype=np.float64) * inv_D3
            U_shift_cache[key] = (c_lo, c_hi, rows_ex, rows_f)
        return U_shift_cache[key]

    def get_U_pp_rel(x_rel, tag, m):
        rk = (x_rel, tag, m)
        if rk not in U_pp_rel:
            p_fn = input_p(x_rel, tag)
            _, pg_fn = stored(x_rel, tag, m)
            rows_m = BLOCK[m]
            # Precompute input_p on even coordinates needed for U00 * convolve on [-34..38)
            p_ev = {c: p_fn(c) for c in range(-64, 68, 2)}
            row = [0] * 72
            for ki, wp in enumerate(rim_pp_int):
                if not wp:
                    continue
                k = ki + 1
                u_ev = {c: p_ev[c + 2 * k] - p_ev[c - 2 * k] for c in range(-54, 58, 2)}
                # Convolve u_ev (supported on even coords only!)
                pu_vals = {}
                for c in range(-34, 38):
                    pu_vals[c] = sum(w * u_ev[c + dk] for dk, w in TAPS[c % 2] if (c + dk) % 2 == 0)
                for idx_c, c in enumerate(range(-34, 38)):
                    kp = D * pu_vals[c] if (c >= 0 and c % 2 == 0) else 0
                    if c in rows_m:
                        kp += sum(w * pu_vals[j] for j, w in rows_m[c].items())
                    up_self = (pg_fn(c + 2 * k) - pg_fn(c - 2 * k)) if (c % 2 == 0) else 0
                    row[idx_c] += wp * (kp - up_self)
            U_pp_rel[rk] = row
        return U_pp_rel[rk]

    def get_U_pp(h, m):
        key = (h, m)
        if key not in U_pp_cache:
            c_lo, c_hi = 2 * (h - 17), 2 * (h + 19)
            rows_ex = [get_U_pp_rel(x - h, tag, m) for x, tag in INPUTS]
            rows_f = np.array(rows_ex, dtype=np.float64) * (1.0 / float(D**4))
            U_pp_cache[key] = (c_lo, c_hi, rows_ex, rows_f)
        return U_pp_cache[key]

    # Precompute outer PA / A matrices for T2 / T3 (exact ints & float64)
    A_int_f = {k: np.array(v, dtype=np.float64) * inv_D for k, v in A_int.items()}
    B_int_f = {k: np.array(v, dtype=np.float64) * inv_D for k, v in B_int.items()}
    PA_near_ex = {}
    PA_near_f = {}
    A_near_ex = {}
    A_near_f = {}
    for hc in range(-27, 1):
        for dh in range(-D_A, D_A + 1):
            hn = hc + dh
            hi = max(hc, hn)
            for mm in (0, 1):
                tids = tpl_by_m[mm]
                pa_rows = [[input_p(hn + near_tpls[tid][0], near_tpls[tid][2])(2 * hi + o) for o in OFFS_A] for tid in tids]
                PA_near_ex[(hc, dh, mm)] = pa_rows
                PA_near_f[(hc, dh, mm)] = np.array(pa_rows, dtype=np.float64) * inv_D
                if abs(dh) <= D_B:
                    a_rows = [[atom(hn + near_tpls[tid][0], near_tpls[tid][2])(2 * hi + o) for o in OFFS_B] for tid in tids]
                    A_near_ex[(hc, dh, mm)] = a_rows
                    A_near_f[(hc, dh, mm)] = np.array(a_rows, dtype=np.float64)

    # Fast zero-allocation padded-window screening for Lower far_laws (h_law in -82..36 -> 119 shifts)
    tol_screen = tol_f * (1.0 - ERR_ENV) - 1e-30

    def screen_far_lo_1d(vec_max_f, hc):
        pad = np.concatenate([np.full(54, vec_max_f[0]), vec_max_f, np.zeros(54)])
        s0 = pad.strides[0]
        win = np.lib.stride_tricks.as_strided(pad, shape=(119, 56), strides=(2 * s0, s0))
        ub = far_f @ win.T
        # Exclude near shifts hc - D_A <= h_law <= hc + D_A (sh_i = h_law + 82)
        lo_ex = max(0, hc - D_A + 82)
        hi_ex = min(119, hc + D_A + 83)
        ub[:, lo_ex:hi_ex] = -1e9
        return np.where(ub > tol_screen)

    def get_far_sparse(m_item):
        kind = m_item[0]
        if kind == "blank":
            return [(0, M_LAW)]
        if kind == "high":
            return high_sparse[m_item[1]]
        _, h_law, lid = m_item
        w56 = far_laws[lid]
        off = 2 * (h_law + 55)
        acc = {}
        for j, wv in enumerate(w56):
            if wv:
                p = off + j
                if p < 0:
                    acc[0] = acc.get(0, 0) + wv
                elif p < 184:
                    acc[p] = acc.get(p, 0) + wv
        return list(acc.items())

    # --- [4/4] Verify ALL 113 blocks ---
    keys = [(0, m, -1) for m in (0, 1)] + [(d, m, z) for d in range(28) for m in (0, 1) for z in (0, 1) if d or m <= z]
    require(len(keys) == 113, "block count")
    total_exact = 0
    failures = 0
    worst_exact_ratio = -1e9
    worst_info = None

    for key in keys:
        d, m, n = key
        ncols = 1 if n < 0 else 184
        C_f = np.zeros((184, ncols), dtype=np.float64)
        C_abs = np.zeros((184, ncols), dtype=np.float64)

        # Store exact-row assembly recipes for on-demand exact Python int evaluation!
        side_terms_ex = []  # list of (transpose_bool, scale_mul, U_ex_rows, V_ex_rows)

        def add_orient(ht, mt, gh, nt, end_flag, transpose):
            d_rel = gh - ht
            hmvs, vmvs = moves(mt, max(nt, 0), d_rel, end_flag)
            G_self_ex, _, G_self_f, _ = get_G_PG(ht, mt)
            G_nbr_ex, PG_nbr_ex, G_nbr_f, PG_nbr_f = get_G_PG(gh, nt)
            c_lo = 2 * (ht - 3)
            c_hi = 2 * (max(ht + 1, gh) + 6)
            sl = slice(OFF_C + c_lo, OFF_C + c_hi)

            # 1) Moves drift: sum w * (G_self - G_target) @ PG_nbr^T
            w_tot = 2 * len(hmvs) + 4 * len(vmvs)
            V_f = w_tot * G_self_f[:, sl]
            move_targets = [((ht + dh_m, mm_m), 2) for dh_m, mm_m in hmvs] + [((ht + dh_m, mm_m), 4) for dh_m, mm_m in vmvs]
            for (th, tm), wt in move_targets:
                _, _, Gt_f, _ = get_G_PG(th, tm)
                V_f = V_f - wt * Gt_f[:, sl]
            PG_sl_f = PG_nbr_f[:, sl]
            prod = V_f @ PG_sl_f.T
            pabs = np.abs(V_f) @ np.abs(PG_sl_f.T)
            if transpose:
                C_f[:] += prod.T; C_abs[:] += pabs.T
            else:
                C_f[:] += prod; C_abs[:] += pabs

            # 2) Shift commutator: U_shift @ PG_nbr^T
            u_lo, u_hi, U_sh_ex, U_sh_f = get_U_shift(ht, mt)
            sl_u = slice(OFF_C + u_lo, OFF_C + u_hi)
            PG_u_f = PG_nbr_f[:, sl_u]
            prod = U_sh_f @ PG_u_f.T
            pabs = np.abs(U_sh_f) @ np.abs(PG_u_f.T)
            if transpose:
                C_f[:] += prod.T; C_abs[:] += pabs.T
            else:
                C_f[:] += prod; C_abs[:] += pabs

            # 3) Y skew: (PA[ht+Y_INDEX] @ (4 Y[mt])) @ PG_nbr[ht+Y_INDEX]^T
            idx_y = [OFF_C + 2 * ht + yi for yi in Y_INDEX]
            LY_f = PA_grid_f[:, idx_y] @ (4.0 * Y_mat_f[mt])
            RY_f = PG_nbr_f[:, idx_y]
            prod = LY_f @ RY_f.T
            pabs = np.abs(LY_f) @ np.abs(RY_f.T)
            if transpose:
                C_f[:] += prod.T; C_abs[:] += pabs.T
            else:
                C_f[:] += prod; C_abs[:] += pabs

            # 4) Z skew: (A[ht+Z_INDEX] @ (4 Z[mt])) @ G_nbr[ht+Z_INDEX]^T
            idx_z = [OFF_C + 2 * ht + zi for zi in Z_INDEX]
            LZ_f = A_grid_f[:, idx_z] @ (4.0 * Z_mat_f[mt])
            RZ_f = G_nbr_f[:, idx_z]
            prod = LZ_f @ RZ_f.T
            pabs = np.abs(LZ_f) @ np.abs(RZ_f.T)
            if transpose:
                C_f[:] += prod.T; C_abs[:] += pabs.T
            else:
                C_f[:] += prod; C_abs[:] += pabs

            # 5) rim_raw: sum_s w_s * ((-V_s A)[idx_s] @ K_m @ PG_nbr[idx_s]^T - PA[idx_s] @ K_m @ (V_s G_nbr)[idx_s]^T)
            idx_s = [OFF_C + 2 * ht + si for si in SITE]
            if has_rim_raw:
                K_pg_f = PG_nbr_f[:, idx_s] @ K_mat_f[mt]  # (ncols, 15)
                PA_K_f = PA_grid_f[:, idx_s] @ K_mat_f[mt]  # (184, 15)
                for s_i, wr in enumerate(rim_raw_int):
                    if not wr:
                        continue
                    s = s_i + 1
                    wf = float(wr) * inv_D
                    NVA_f = np.zeros((184, nS), dtype=np.float64)
                    VG_f = np.zeros((G_nbr_f.shape[0], nS), dtype=np.float64)
                    for p_i, c_idx in enumerate(idx_s):
                        if (c_idx - OFF_C) % 2 == 1:
                            NVA_f[:, p_i] = -(A_grid_f[:, c_idx + 2 * s] - A_grid_f[:, c_idx - 2 * s])
                            VG_f[:, p_i] = G_nbr_f[:, c_idx + 2 * s] - G_nbr_f[:, c_idx - 2 * s]
                    p1 = (wf * NVA_f) @ K_pg_f.T - (wf * PA_K_f) @ VG_f.T
                    a1 = np.abs(wf * NVA_f) @ np.abs(K_pg_f.T) + np.abs(wf * PA_K_f) @ np.abs(VG_f.T)
                    if transpose:
                        C_f[:] += p1.T; C_abs[:] += a1.T
                    else:
                        C_f[:] += p1; C_abs[:] += a1

            # 6) rim_PP: U_pp @ PG_nbr^T
            if has_rim_pp:
                p_lo, p_hi, U_pp_ex, U_pp_f = get_U_pp(ht, mt)
                sl_p = slice(OFF_C + p_lo, OFF_C + p_hi)
                PG_p_f = PG_nbr_f[:, sl_p]
                prod = U_pp_f @ PG_p_f.T
                pabs = np.abs(U_pp_f) @ np.abs(PG_p_f.T)
                if transpose:
                    C_f[:] += prod.T; C_abs[:] += pabs.T
                else:
                    C_f[:] += prod; C_abs[:] += pabs

            side_terms_ex.append((transpose, ht, mt, gh, nt, move_targets, c_lo, c_hi))

        add_orient(-d, m, 0, n, n < 0, False)
        if n >= 0:
            add_orient(0, n, -d, m, False, True)
            if d <= D_A:
                idx_a = [OFF_C + o for o in OFFS_A]
                Ms_f = 0.5 * (A_int_f[(d, m, n)] + A_int_f[(-d, n, m)].T)
                L_a = PA_grid_f[:, idx_a] @ Ms_f
                R_a = PA_grid_f[:, idx_a]
                C_f += L_a @ R_a.T
                C_abs += np.abs(L_a) @ np.abs(R_a.T)
            if d <= D_B:
                idx_b = [OFF_C + o for o in OFFS_B]
                Ms_f = 0.5 * (B_int_f[(d, m, n)] + B_int_f[(-d, n, m)].T)
                L_b = A_grid_f[:, idx_b] @ Ms_f
                R_b = A_grid_f[:, idx_b]
                C_f += L_b @ R_b.T
                C_abs += np.abs(L_b) @ np.abs(R_b.T)

        # Build T2_f, T2_abs (1404 x ncols) via fast BLAS matmuls
        G_r_ex, PG_r_ex, G_r_f, PG_r_f = get_G_PG(0, n)
        t2_f_parts = []
        t2_abs_parts = []
        near_meta_L = []
        for dh in range(-D_A, D_A + 1):
            hn = -d + dh
            hi = max(-d, hn)
            idx_la = [OFF_C + 2 * hi + o for o in OFFS_A]
            idx_lb = [OFF_C + 2 * hi + o for o in OFFS_B]
            for mp in (0, 1):
                RA_f = PG_r_f[:, idx_la] @ A_int_f[(-dh, mp, m)].T  # (ncols, 8)
                PA_u = PA_near_f[(-d, dh, mp)]                      # (78, 8)
                blk_f = -0.5 * (PA_u @ RA_f.T)
                blk_a = 0.5 * (np.abs(PA_u) @ np.abs(RA_f.T))
                if abs(dh) <= D_B:
                    RB_f = G_r_f[:, idx_lb] @ B_int_f[(-dh, mp, m)].T
                    A_u = A_near_f[(-d, dh, mp)]
                    blk_f = blk_f - 0.5 * (A_u @ RB_f.T)
                    blk_a = blk_a + 0.5 * (np.abs(A_u) @ np.abs(RB_f.T))
                t2_f_parts.append(blk_f)
                t2_abs_parts.append(blk_a)
                for tid in tpl_by_m[mp]:
                    near_meta_L.append((dh, mp, hn, tid))
        T2_f = np.vstack(t2_f_parts)
        T2_abs = np.vstack(t2_abs_parts)

        T3_f = None
        T3_abs = None
        near_meta_R = None
        if n >= 0:
            G_l_ex, PG_l_ex, G_l_f, PG_l_f = get_G_PG(-d, m)
            t3_f_parts = []
            t3_abs_parts = []
            near_meta_R = []
            for dh_r in range(-D_A, D_A + 1):
                hi_r = max(0, dh_r)
                idx_ra = [OFF_C + 2 * hi_r + o for o in OFFS_A]
                idx_rb = [OFF_C + 2 * hi_r + o for o in OFFS_B]
                for mn in (0, 1):
                    RA_f = PG_l_f[:, idx_ra] @ A_int_f[(-dh_r, mn, n)].T
                    PA_u = PA_near_f[(0, dh_r, mn)]
                    blk_f = -0.5 * (PA_u @ RA_f.T)
                    blk_a = 0.5 * (np.abs(PA_u) @ np.abs(RA_f.T))
                    if abs(dh_r) <= D_B:
                        RB_f = G_l_f[:, idx_rb] @ B_int_f[(-dh_r, mn, n)].T
                        A_u = A_near_f[(0, dh_r, mn)]
                        blk_f = blk_f - 0.5 * (A_u @ RB_f.T)
                        blk_a = blk_a + 0.5 * (np.abs(A_u) @ np.abs(RB_f.T))
                    t3_f_parts.append(blk_f)
                    t3_abs_parts.append(blk_a)
                    for tid in tpl_by_m[mn]:
                        near_meta_R.append((dh_r, mn, dh_r, tid))
            T3_f = np.vstack(t3_f_parts)
            T3_abs = np.vstack(t3_abs_parts)

        # On-demand 100% exact Python big-int evaluator for C, T2, T3 (cached per block!)
        C_exact_cache = [None]
        T2_exact_cache = {}
        T3_exact_cache = {}

        def get_C_exact():
            if C_exact_cache[0] is not None:
                return C_exact_cache[0]
            C_ex = [[0] * ncols for _ in range(184)]
            for (transpose, ht, mt, gh, nt, move_targets, c_lo, c_hi) in side_terms_ex:
                G_self_ex, _, _, _ = get_G_PG(ht, mt)
                G_nbr_ex, PG_nbr_ex, _, _ = get_G_PG(gh, nt)
                w_tot = sum(wt for _, wt in move_targets)
                t_list = [(get_G_PG(th, tm)[0], wt) for (th, tm), wt in move_targets]
                u_lo, u_hi, U_sh_ex, _ = get_U_shift(ht, mt)
                idx_y = [OFF_C + 2 * ht + yi for yi in Y_INDEX]
                idx_z = [OFF_C + 2 * ht + zi for zi in Z_INDEX]
                idx_s = [OFF_C + 2 * ht + si for si in SITE]
                ym = Y_mat_ex[mt]
                zm = Z_mat_ex[mt]
                km = K_mat_ex[mt]
                n_r = 184
                n_c = ncols if not transpose else 184
                sl_m = range(OFF_C + c_lo, OFF_C + c_hi)
                sl_u = range(OFF_C + u_lo, OFF_C + u_hi)
                if has_rim_pp:
                    p_lo, p_hi, U_pp_ex, _ = get_U_pp(ht, mt)
                    sl_p = range(OFF_C + p_lo, OFF_C + p_hi)
                if has_rim_raw:
                    k_pg = [[sum(km[p][q] * PG_nbr_ex[j][idx_s[q]] for q in range(nS)) for p in range(nS)] for j in range(n_c)]
                    k_vg_by_s = {}
                    for s_i, wr in enumerate(rim_raw_int):
                        if not wr:
                            continue
                        s = s_i + 1
                        k_vg_by_s[s] = (
                            wr * MUL_RAW,
                            [[sum(km[p][q] * ((G_nbr_ex[j][idx_s[q] + 2 * s] - G_nbr_ex[j][idx_s[q] - 2 * s]) if (idx_s[q] - OFF_C) % 2 == 1 else 0)
                                  for q in range(nS)) for p in range(nS)] for j in range(n_c)],
                        )

                for i in range(n_r):
                    # Combine levels for moves + U_shift + Y into one sparse vector over PG_nbr_ex!
                    pg_vec = {}
                    gs_i = G_self_ex[i]
                    for idx_c in sl_m:
                        v_mv = w_tot * gs_i[idx_c] - sum(wt * gt_ex[i][idx_c] for gt_ex, wt in t_list)
                        if v_mv:
                            pg_vec[idx_c] = pg_vec.get(idx_c, 0) + v_mv * D * MUL_B0
                    ush_i = U_sh_ex[i]
                    for loc_k, idx_c in enumerate(sl_u):
                        uv = ush_i[loc_k]
                        if uv:
                            pg_vec[idx_c] = pg_vec.get(idx_c, 0) + uv * MUL_B0
                    pa_y = [PA_grid_ex[i][idx_c] for idx_c in idx_y]
                    for q_i, idx_c in enumerate(idx_y):
                        vy = 4 * D * sum(pa_y[p_i] * ym[p_i][q_i] for p_i in range(len(Y_INDEX)))
                        if vy:
                            pg_vec[idx_c] = pg_vec.get(idx_c, 0) + vy * MUL_B0
                    if has_rim_pp:
                        upp_i = U_pp_ex[i]
                        for loc_k, idx_c in enumerate(sl_p):
                            pv = upp_i[loc_k]
                            if pv:
                                pg_vec[idx_c] = pg_vec.get(idx_c, 0) + pv
                    pg_nz = [(idx_c, val) for idx_c, val in pg_vec.items() if val]

                    a_z = [A_grid_ex[i][idx_c] for idx_c in idx_z]
                    z_nz = []
                    for q_i, idx_c in enumerate(idx_z):
                        vz = 4 * (D**3) * sum(a_z[p_i] * zm[p_i][q_i] for p_i in range(len(Z_INDEX)))
                        if vz:
                            z_nz.append((idx_c, vz * MUL_B0))

                    if has_rim_raw:
                        pa_s = [PA_grid_ex[i][idx_c] for idx_c in idx_s]
                        nva_by_s = {
                            s: [(-(A_grid_ex[i][c_idx + 2 * s] - A_grid_ex[i][c_idx - 2 * s]) if (c_idx - OFF_C) % 2 == 1 else 0) for c_idx in idx_s]
                            for s in k_vg_by_s
                        }

                    for j in range(n_c):
                        pg_j = PG_nbr_ex[j]
                        g_j = G_nbr_ex[j]
                        dv = sum(val * pg_j[idx_c] for idx_c, val in pg_nz)
                        if z_nz:
                            dv += sum(val * g_j[idx_c] for idx_c, val in z_nz)
                        if has_rim_raw:
                            kp_j = k_pg[j]
                            for s, (w_mul, kvg_list) in k_vg_by_s.items():
                                nva = nva_by_s[s]
                                kvg_j = kvg_list[j]
                                dv += (sum(nva[p] * kp_j[p] for p in range(nS)) - sum(pa_s[p] * kvg_j[p] for p in range(nS))) * w_mul
                        if dv:
                            if transpose:
                                C_ex[j][i] += dv
                            else:
                                C_ex[i][j] += dv

            if n >= 0 and d <= D_A:
                Mp = A_int[(d, m, n)]
                Mm = A_int[(-d, n, m)]
                Ms = [[Mp[p][q] + Mm[q][p] for q in range(len(OFFS_A))] for p in range(len(OFFS_A))]
                idx_a = [OFF_C + o for o in OFFS_A]
                pa_v = [[PA_grid_ex[i][c] for c in idx_a] for i in range(184)]
                Rm = [[sum(Ms[p][q] * pa_v[j][q] for q in range(len(OFFS_A))) for p in range(len(OFFS_A))] for j in range(184)]
                for i in range(184):
                    pi = pa_v[i]
                    ri = C_ex[i]
                    for j in range(184):
                        sv = sum(pi[p] * Rm[j][p] for p in range(len(OFFS_A)))
                        if sv:
                            ri[j] += sv * H_D3
            if n >= 0 and d <= D_B:
                Mp = B_int[(d, m, n)]
                Mm = B_int[(-d, n, m)]
                Ms = [[Mp[p][q] + Mm[q][p] for q in range(len(OFFS_B))] for p in range(len(OFFS_B))]
                idx_b = [OFF_C + o for o in OFFS_B]
                a_v = [[A_grid_ex[i][c] for c in idx_b] for i in range(184)]
                Rm = [[sum(Ms[p][q] * a_v[j][q] for q in range(len(OFFS_B))) for p in range(len(OFFS_B))] for j in range(184)]
                for i in range(184):
                    ai = a_v[i]
                    ri = C_ex[i]
                    for j in range(184):
                        sv = sum(ai[p] * Rm[j][p] for p in range(len(OFFS_B)))
                        if sv:
                            ri[j] += sv * H_D5
            C_exact_cache[0] = C_ex
            return C_ex

        def get_t2_exact(iL):
            if iL not in T2_exact_cache:
                dh, mp, hn, tid = near_meta_L[iL]
                hi = max(-d, hn)
                loc_tid = tpl_by_m[mp].index(tid)
                pa_u = PA_near_ex[(-d, dh, mp)][loc_tid]
                MA = A_int[(-dh, mp, m)]
                idx_la = [OFF_C + 2 * hi + o for o in OFFS_A]
                w_a = [sum(pa_u[p] * MA[p][q] for p in range(len(OFFS_A))) for q in range(len(OFFS_A))]
                row = [-H_D1 * sum(w_a[q] * PG_r_ex[j][idx_la[q]] for q in range(len(OFFS_A))) for j in range(ncols)]
                if abs(dh) <= D_B:
                    a_u = A_near_ex[(-d, dh, mp)][loc_tid]
                    MB = B_int[(-dh, mp, m)]
                    idx_lb = [OFF_C + 2 * hi + o for o in OFFS_B]
                    w_b = [sum(a_u[p] * MB[p][q] for p in range(len(OFFS_B))) for q in range(len(OFFS_B))]
                    for j in range(ncols):
                        row[j] -= H_D3 * sum(w_b[q] * G_r_ex[j][idx_lb[q]] for q in range(len(OFFS_B)))
                T2_exact_cache[iL] = row
            return T2_exact_cache[iL]

        def get_t3_exact(iR):
            if iR not in T3_exact_cache:
                dh_r, mn, _, tid = near_meta_R[iR]
                hi_r = max(0, dh_r)
                loc_tid = tpl_by_m[mn].index(tid)
                pa_u = PA_near_ex[(0, dh_r, mn)][loc_tid]
                MA = A_int[(-dh_r, mn, n)]
                idx_ra = [OFF_C + 2 * hi_r + o for o in OFFS_A]
                w_a = [sum(pa_u[p] * MA[p][q] for p in range(len(OFFS_A))) for q in range(len(OFFS_A))]
                row = [-H_D1 * sum(w_a[q] * PG_l_ex[i][idx_ra[q]] for q in range(len(OFFS_A))) for i in range(184)]
                if abs(dh_r) <= D_B:
                    a_u = A_near_ex[(0, dh_r, mn)][loc_tid]
                    MB = B_int[(-dh_r, mn, n)]
                    idx_rb = [OFF_C + 2 * hi_r + o for o in OFFS_B]
                    w_b = [sum(a_u[p] * MB[p][q] for p in range(len(OFFS_B))) for q in range(len(OFFS_B))]
                    for i in range(184):
                        row[i] -= H_D3 * sum(w_b[q] * G_l_ex[i][idx_rb[q]] for q in range(len(OFFS_B)))
                T3_exact_cache[iR] = row
            return T3_exact_cache[iR]

        def exact_eval_pair(sL_sp, t2_row, sR_sp, t3_row):
            C_ex = get_C_exact()
            val = 0
            for i, wi in sL_sp:
                row_i = C_ex[i]
                val += wi * sum(row_i[j] * wj for j, wj in sR_sp)
            if t2_row is not None:
                val += M_LAW * sum(t2_row[j] * wj for j, wj in sR_sp)
            if t3_row is not None:
                val += M_LAW * sum(wi * t3_row[i] for i, wi in sL_sp)
            return val

        C_err = ERR_F * (np.abs(C_f) + C_abs)
        T2_err = ERR_F * (np.abs(T2_f) + T2_abs)
        C_up = C_f + C_err
        C_up1 = C_up + ERR_ENV * np.abs(C_up)
        T2_up = T2_f + T2_err
        ML_f = np.vstack([near_f_by_h[-d + dh][tpl_by_m[mp]] for dh in range(-D_A, D_A + 1) for mp in (0, 1)])
        vHL = high_valid_h[-d]
        hf_L = high_f[vHL]

        def rec_lo(val, thr, scale_den, info):
            nonlocal total_exact, failures, worst_exact_ratio, worst_info
            total_exact += 1
            if val > thr:
                failures += 1
            r_val = val / scale_den
            if r_val > worst_exact_ratio:
                worst_exact_ratio = r_val
                worst_info = info

        if n < 0:
            v_near_up = (ML_f @ C_up1 + T2_up)[:, 0]
            for iL in np.where(v_near_up > tol_screen)[0].tolist():
                _, _, hn, tid = near_meta_L[iL]
                C_ex = get_C_exact()
                t2r = get_t2_exact(iL)
                val = sum(wi * C_ex[i][0] for i, wi in near_exact_by_h[hn][tid]) + M_LAW * t2r[0]
                rec_lo(val, TOL_1, S_EFF * M_LAW, (key, "end_near", iL))

            c0_up1 = C_up1[:, 0]
            if float(c0_up1[0]) > tol_screen:
                C_ex = get_C_exact()
                rec_lo(M_LAW * C_ex[0][0], TOL_1, S_EFF * M_LAW, (key, "end_blank"))
            for loc_h in np.where((hf_L @ c0_up1) > tol_screen)[0].tolist():
                ih = vHL[loc_h]
                C_ex = get_C_exact()
                val = sum(wi * C_ex[i][0] for i, wi in high_sparse[ih])
                rec_lo(val, TOL_1, S_EFF * M_LAW, (key, "end_high", ih))
            lids_L, sh_L = screen_far_lo_1d(c0_up1, -d)
            for lid, sh_i in zip(lids_L.tolist(), sh_L.tolist()):
                h_law = sh_i - 82
                C_ex = get_C_exact()
                val = sum(wi * C_ex[i][0] for i, wi in get_far_sparse(("far", h_law, lid)))
                rec_lo(val, TOL_1, S_EFF * M_LAW, (key, "end_far", h_law, lid))
            continue

        T3_err = ERR_F * (np.abs(T3_f) + T3_abs)
        T3_up = T3_f + T3_err
        T3_up1 = T3_up + ERR_ENV * np.abs(T3_up)
        MR_f = np.vstack([near_f_by_h[dh_r][tpl_by_m[mn]] for dh_r in range(-D_A, D_A + 1) for mn in (0, 1)])
        vHR = high_valid_h[0]
        hf_R = high_f[vHR]

        NL_up = ML_f @ C_up1 + T2_up
        NL_up1 = NL_up + ERR_ENV * np.abs(NL_up)
        NR_up_col = C_up1 @ MR_f.T + T3_up.T
        NR_up1_col = NR_up_col + ERR_ENV * np.abs(NR_up_col)

        # 1) NN
        NN_up = NL_up1 @ MR_f.T + ML_f @ T3_up1.T
        cL, cR = np.where(NN_up > tol_screen)
        for iL, iR in zip(cL.tolist(), cR.tolist()):
            _, _, hnL, tidL = near_meta_L[iL]
            _, _, hnR, tidR = near_meta_R[iR]
            val = exact_eval_pair(near_exact_by_h[hnL][tidL], get_t2_exact(iL), near_exact_by_h[hnR][tidR], get_t3_exact(iR))
            rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "NN", iL, iR))

        # 2) NB, NH, NF (exact per-shift padded matmul, zero false group hits!)
        act_NL = np.where(NL_up1.max(axis=1) > tol_screen)[0]
        if len(act_NL) > 0:
            M_nf = NL_up1[act_NL]
            for il_loc in np.where(M_nf[:, 0] > tol_screen)[0].tolist():
                iL = int(act_NL[il_loc])
                _, _, hnL, tidL = near_meta_L[iL]
                val = exact_eval_pair(near_exact_by_h[hnL][tidL], get_t2_exact(iL), [(0, M_LAW)], None)
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "NB", iL))
            for il_loc, rh_loc in zip(*np.where((M_nf @ hf_R.T) > tol_screen)):
                iL = int(act_NL[int(il_loc)])
                ih = vHR[int(rh_loc)]
                _, _, hnL, tidL = near_meta_L[iL]
                val = exact_eval_pair(near_exact_by_h[hnL][tidL], get_t2_exact(iL), high_sparse[ih], None)
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "NH", iL, ih))
            lids_R, sh_R = screen_far_lo_1d(M_nf.max(axis=0), 0)
            if len(lids_R) > 0:
                M_pad = np.hstack([np.repeat(M_nf[:, 0:1], 54, axis=1), M_nf, np.zeros((len(act_NL), 54), dtype=np.float64)])
                for sh_i in np.unique(sh_R).tolist():
                    lids_s = lids_R[sh_R == sh_i]
                    off = 2 * sh_i
                    nf_s = M_pad[:, off : off + 56] @ far_f[lids_s].T
                    h_law = sh_i - 82
                    for il_loc, loc_r in zip(*np.where(nf_s > tol_screen)):
                        iL = int(act_NL[int(il_loc)])
                        lid = int(lids_s[int(loc_r)])
                        _, _, hnL, tidL = near_meta_L[iL]
                        val = exact_eval_pair(near_exact_by_h[hnL][tidL], get_t2_exact(iL), get_far_sparse(("far", h_law, lid)), None)
                        rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "NF", iL, h_law, lid))

        # 3) BN, HN, FN
        act_NR = np.where(NR_up1_col.max(axis=0) > tol_screen)[0]
        if len(act_NR) > 0:
            M_fn = NR_up1_col[:, act_NR]  # (184, len(act_NR))
            for ir_loc in np.where(M_fn[0, :] > tol_screen)[0].tolist():
                iR = int(act_NR[ir_loc])
                _, _, hnR, tidR = near_meta_R[iR]
                val = exact_eval_pair([(0, M_LAW)], None, near_exact_by_h[hnR][tidR], get_t3_exact(iR))
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "BN", iR))
            for lh_loc, ir_loc in zip(*np.where((hf_L @ M_fn) > tol_screen)):
                ih = vHL[int(lh_loc)]
                iR = int(act_NR[int(ir_loc)])
                _, _, hnR, tidR = near_meta_R[iR]
                val = exact_eval_pair(high_sparse[ih], None, near_exact_by_h[hnR][tidR], get_t3_exact(iR))
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "HN", ih, iR))
            lids_L, sh_L = screen_far_lo_1d(M_fn.max(axis=1), -d)
            if len(lids_L) > 0:
                M_pad = np.vstack([np.repeat(M_fn[0:1, :], 54, axis=0), M_fn, np.zeros((54, len(act_NR)), dtype=np.float64)])
                for sh_i in np.unique(sh_L).tolist():
                    lids_s = lids_L[sh_L == sh_i]
                    off = 2 * sh_i
                    fn_s = far_f[lids_s] @ M_pad[off : off + 56, :]
                    h_law = sh_i - 82
                    for loc_l, ir_loc in zip(*np.where(fn_s > tol_screen)):
                        lid = int(lids_s[int(loc_l)])
                        iR = int(act_NR[int(ir_loc)])
                        _, _, hnR, tidR = near_meta_R[iR]
                        val = exact_eval_pair(get_far_sparse(("far", h_law, lid)), None, near_exact_by_h[hnR][tidR], get_t3_exact(iR))
                        rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "FN", h_law, lid, iR))

        # 4) FB, FH, FF (bidirectional smaller-side per-shift padded matmul)
        if float(C_up1.max()) > tol_screen:
            c_rmax = C_up1.max(axis=1)
            c_cmax = C_up1.max(axis=0)
            # {Blank, High} x {Blank, High}
            bh_L_rows = [C_up1[0:1, :]]
            bh_L_meta = [("blank",)]
            HC = hf_L @ C_up1
            HC1 = HC + ERR_ENV * np.abs(HC)
            act_HL = np.where(HC1.max(axis=1) > tol_screen)[0]
            if len(act_HL) > 0:
                bh_L_rows.append(HC1[act_HL])
                for loc_h in act_HL.tolist():
                    bh_L_meta.append(("high", vHL[loc_h]))
            M_bh_L = np.vstack(bh_L_rows)
            for il in np.where(M_bh_L[:, 0] > tol_screen)[0].tolist():
                val = exact_eval_pair(get_far_sparse(bh_L_meta[il]), None, [(0, M_LAW)], None)
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "BH_B", bh_L_meta[il]))
            for il, rh_loc in zip(*np.where((M_bh_L @ hf_R.T) > tol_screen)):
                ih_r = vHR[int(rh_loc)]
                val = exact_eval_pair(get_far_sparse(bh_L_meta[int(il)]), None, high_sparse[ih_r], None)
                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "BH_H", bh_L_meta[int(il)], ih_r))

            lids_L0, sh_L0 = screen_far_lo_1d(c_rmax, -d)
            lids_R0, sh_R0 = screen_far_lo_1d(c_cmax, 0)

            # {Blank, High} x Far_R
            if len(lids_R0) > 0 and float(M_bh_L.max()) > tol_screen:
                lids_R1, sh_R1 = screen_far_lo_1d(M_bh_L.max(axis=0), 0)
                if len(lids_R1) > 0:
                    M_pad = np.hstack([np.repeat(M_bh_L[:, 0:1], 54, axis=1), M_bh_L, np.zeros((M_bh_L.shape[0], 54), dtype=np.float64)])
                    for sh_i in np.unique(sh_R1).tolist():
                        lids_s = lids_R1[sh_R1 == sh_i]
                        off = 2 * sh_i
                        res = M_pad[:, off : off + 56] @ far_f[lids_s].T
                        h_law = sh_i - 82
                        for il, loc_r in zip(*np.where(res > tol_screen)):
                            lid = int(lids_s[int(loc_r)])
                            val = exact_eval_pair(get_far_sparse(bh_L_meta[int(il)]), None, get_far_sparse(("far", h_law, lid)), None)
                            rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "BH_F", bh_L_meta[int(il)], h_law, lid))

            # Far_L x {Blank, High}
            if len(lids_L0) > 0:
                CH_R = np.hstack([C_up1[:, 0:1], C_up1 @ hf_R.T])
                CH_R1 = CH_R + ERR_ENV * np.abs(CH_R)
                if float(CH_R1.max()) > tol_screen:
                    lids_L1, sh_L1 = screen_far_lo_1d(CH_R1.max(axis=1), -d)
                    if len(lids_L1) > 0:
                        M_pad = np.vstack([np.repeat(CH_R1[0:1, :], 54, axis=0), CH_R1, np.zeros((54, CH_R1.shape[1]), dtype=np.float64)])
                        for sh_i in np.unique(sh_L1).tolist():
                            lids_s = lids_L1[sh_L1 == sh_i]
                            off = 2 * sh_i
                            res = far_f[lids_s] @ M_pad[off : off + 56, :]
                            h_law = sh_i - 82
                            for loc_l, ic_r in zip(*np.where(res > tol_screen)):
                                lid = int(lids_s[int(loc_l)])
                                sp_r = [(0, M_LAW)] if int(ic_r) == 0 else high_sparse[vHR[int(ic_r) - 1]]
                                val = exact_eval_pair(get_far_sparse(("far", h_law, lid)), None, sp_r, None)
                                rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "F_BH", h_law, lid, int(ic_r)))

            # Far_L x Far_R
            if len(lids_L0) > 0 and len(lids_R0) > 0:
                if len(lids_L0) <= len(lids_R0):
                    C_pad_v = np.vstack([np.repeat(C_up1[0:1, :], 54, axis=0), C_up1, np.zeros((54, 184), dtype=np.float64)])
                    l_rows = []
                    l_meta = []
                    for sh_i in np.unique(sh_L0).tolist():
                        lids_s = lids_L0[sh_L0 == sh_i]
                        off = 2 * sh_i
                        lc = far_f[lids_s] @ C_pad_v[off : off + 56, :]
                        lc1 = lc + ERR_ENV * np.abs(lc)
                        keep = np.where(lc1.max(axis=1) > tol_screen)[0]
                        if len(keep) > 0:
                            l_rows.append(lc1[keep])
                            h_law = sh_i - 82
                            for kk in keep.tolist():
                                l_meta.append((h_law, int(lids_s[kk])))
                    if l_rows:
                        M_L = np.vstack(l_rows)
                        lids_R2, sh_R2 = screen_far_lo_1d(M_L.max(axis=0), 0)
                        if len(lids_R2) > 0:
                            M_pad = np.hstack([np.repeat(M_L[:, 0:1], 54, axis=1), M_L, np.zeros((M_L.shape[0], 54), dtype=np.float64)])
                            for sh_i in np.unique(sh_R2).tolist():
                                lids_s = lids_R2[sh_R2 == sh_i]
                                off = 2 * sh_i
                                ff = M_pad[:, off : off + 56] @ far_f[lids_s].T
                                h_r = sh_i - 82
                                for il, loc_r in zip(*np.where(ff > tol_screen)):
                                    h_l, lid_l = l_meta[int(il)]
                                    lid_r = int(lids_s[int(loc_r)])
                                    val = exact_eval_pair(get_far_sparse(("far", h_l, lid_l)), None, get_far_sparse(("far", h_r, lid_r)), None)
                                    rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "FF", h_l, lid_l, h_r, lid_r))
                else:
                    C_pad_h = np.hstack([np.repeat(C_up1[:, 0:1], 54, axis=1), C_up1, np.zeros((184, 54), dtype=np.float64)])
                    r_cols = []
                    r_meta = []
                    for sh_i in np.unique(sh_R0).tolist():
                        lids_s = lids_R0[sh_R0 == sh_i]
                        off = 2 * sh_i
                        rc = C_pad_h[:, off : off + 56] @ far_f[lids_s].T
                        rc1 = rc + ERR_ENV * np.abs(rc)
                        keep = np.where(rc1.max(axis=0) > tol_screen)[0]
                        if len(keep) > 0:
                            r_cols.append(rc1[:, keep])
                            h_law = sh_i - 82
                            for kk in keep.tolist():
                                r_meta.append((h_law, int(lids_s[kk])))
                    if r_cols:
                        M_R = np.hstack(r_cols)
                        lids_L2, sh_L2 = screen_far_lo_1d(M_R.max(axis=1), -d)
                        if len(lids_L2) > 0:
                            M_pad = np.vstack([np.repeat(M_R[0:1, :], 54, axis=0), M_R, np.zeros((54, M_R.shape[1]), dtype=np.float64)])
                            for sh_i in np.unique(sh_L2).tolist():
                                lids_s = lids_L2[sh_L2 == sh_i]
                                off = 2 * sh_i
                                ff = far_f[lids_s] @ M_pad[off : off + 56, :]
                                h_l = sh_i - 82
                                for loc_l, ir in zip(*np.where(ff > tol_screen)):
                                    lid_l = int(lids_s[int(loc_l)])
                                    h_r, lid_r = r_meta[int(ir)]
                                    val = exact_eval_pair(get_far_sparse(("far", h_l, lid_l)), None, get_far_sparse(("far", h_r, lid_r)), None)
                                    rec_lo(val, TOL_2, S_EFF * M_LAW * M_LAW, (key, "FF", h_l, lid_l, h_r, lid_r))

    require(failures == 0, f"LOWER certification failed with {failures} violations (worst={worst_exact_ratio:+.3e} at {worst_info})")
    print(f"[LOWER] [4/4] ALL 113/113 blocks PASSED in {time.perf_counter()-t0:.2f}s | exact_evals={total_exact:,} | worst={worst_exact_ratio:+.3e} | mu >= {float(lo_q):.12f}", file=sys.stderr, flush=True)
    return lo_q


# =============================================================================
# PART 2: EXACT UPPER BOUND VERIFIER (ALL 2,486 BLOCKS)
# =============================================================================
def verify_upper(c):
    t0 = time.perf_counter()
    g_al = c["ALIEN_UPPER_GAUGE_V3"]
    D_A = int(g_al["D_A"])
    A_DHS = list(range(-D_A, D_A + 1))
    CORE_DHS = [int(v) for v in g_al["CORE_DHS"]]
    OFFS_A = [int(v) for v in g_al["OFFS_A"]]
    SC_IDX = [int(v) for v in g_al["SC_IDX"]]
    AX_IDX = [int(v) for v in g_al["AX_IDX"]]
    nOJ = 9
    nJ_sc = 5
    N_MF = 5
    R_AUX = int(g_al["R_AUX"])
    RAW_SPECS = [tuple(int(x) for x in sp) for sp in g_al["RAW_SPECS"]]
    rim_raw_int = [int(v) for v in g_al["rim_raw"]]
    R_PP = int(g_al["R_PP"])
    rim_pp_int = [int(v) for v in g_al["rim_pp"]]
    W_phi_int = [[int(v) for v in row] for row in g_al["W_phi"]]
    require(all(v == 0 for row in W_phi_int for v in row), "expected W_phi == 0")

    M0_int = {int(dh): [[int(v) for v in row] for row in mat] for dh, mat in g_al["M0"].items()}
    ML_int = {tuple(int(x) for x in k.split(",")): [[int(v) for v in row] for row in mat] for k, mat in g_al["ML"].items()}
    MR_int = {tuple(int(x) for x in k.split(",")): [[int(v) for v in row] for row in mat] for k, mat in g_al["MR"].items()}

    T = c["steps"]
    B = int(c["siteScale"])
    S = int(c["scale"])
    bot = int(c["bottom"])
    f_dep = int(c["depth"])
    L = int(c["low"])
    U = int(c["high"])
    H = int(c["last"])
    K = c["sites"]
    Y = c["flux"]
    A = c["shifts"]
    A0 = int(c["markScale"])
    theta = c["bias"]
    masks = c["masks"]
    n_masks = len(masks)
    flags = range(n_masks)
    n = len(T[0])
    r = len(T) // 2
    marked = range(n)
    m = bot + len(K[0]) - 1 - (n - 1) * len(c["colors"])
    D_steps = sum(M[0][0] for M in T)
    lo_base = min(bot - len(A), L)
    hi_base = max(m + len(A), H)
    lo_ext = min(lo_base, bot - r - R_PP)
    hi_ext = max(hi_base, m + r + R_PP)
    cutoff = max(2 * f_dep + 1, r + m - bot + 2, r + m - L + 1, H + r - bot + 1) + 1
    target = {k: (masks.index(k) if k in masks else k % 8) for k in range(16)}

    X_MIN_A = lo_ext - r
    N_Y_STEPS = (hi_ext + 2 * r) - X_MIN_A + 1
    N_Y = n * N_Y_STEPS
    X0_OFF = -3 - X_MIN_A
    H_ZERO_IDX = 25 + X0_OFF

    speed_q = Q(sum((k + 1) * a for k, a in enumerate(A)) + sum((k + 1) * p for k, p in enumerate(rim_pp_int)), S)
    require(speed_q > 0, "speed > 0")
    mu_q = Q(1, 1) / speed_q

    SCALE_C = S * (B**2) * (A0**2) * (D_steps**4)
    M_CAT = math.factorial(n) * B * (A0**2) * D_steps
    DIR_MUL = (B * B * D_steps * D_steps) // 4
    T23_MUL = (B * D_steps) // 4
    require((B * D_steps) % 4 == 0, "B*D_steps divisible by 4")

    feats = [[((masks[u] >> b) & 1) for b in range(4)] + [1 if u == 7 else 0] for u in range(n_masks)]
    MJ_int = {}
    MJ_f = {}
    inv_2S = 1.0 / float(2 * S)
    for dh in A_DHS:
        base_m = M0_int[dh]
        for u in flags:
            for v in flags:
                M_mat = [row[:] for row in base_m]
                if dh in CORE_DHS:
                    for kf in range(N_MF):
                        if feats[u][kf]:
                            ml = ML_int[(dh, kf)]
                            for ri in range(nJ_sc):
                                for ci in range(nJ_sc):
                                    M_mat[ri][ci] += ml[ri][ci]
                        if feats[v][kf]:
                            mr = MR_int[(dh, kf)]
                            for ri in range(nJ_sc):
                                for ci in range(nJ_sc):
                                    M_mat[ri][ci] += mr[ri][ci]
                MJ_int[(dh, u, v)] = M_mat
                MJ_f[(dh, u, v)] = np.array(M_mat, dtype=np.float64) * inv_2S

    def apply_D_jump_int(v10):
        return [v10[SC_IDX[ri + 1]] - v10[SC_IDX[ri]] for ri in range(5)] + [v10[i] for i in AX_IDX]

    def support(lo_v, hi_v, C_list):
        return [t * n + j for t in range(lo_v, hi_v + 1) for j in (marked if t in C_list else [0])]

    sites = support(bot, m, c["colors"])
    aux = support(L, H, c["auxFlux"])
    flux = [(i, j) for i, j in it.combinations(aux, 2) if i // n <= U or i % n or j % n]
    raw = c["rawSupport"]
    Z = c["rawFlux"]
    pairs = list(it.combinations(raw, 2))
    W = [[(i, j, z - B * int(i == j >= 0 and not i % n)) for i, row in zip(sites, M) for j, z in zip(sites, row)] for M in K]

    def auxval(label, j):
        return -j if label == j else int(label < j)

    fact = math.factorial(n)
    def cone_fn(x_val, values, label):
        return fact * A0 * x_val + sum(n * auxval(label, j) * (A0 * values[j] + theta[j] * x_val) * (fact // (j * (j + 1))) for j in range(1, n))

    @lru_cache(None)
    def ext(i, label):
        e, t = divmod(i, n)
        w = A0 * sum(M[t][0] for M in T[: max(0, e + r + 1)])
        if -r <= e <= r:
            w += sum(T[e + r][t][j] * (A0 * auxval(label, j) - theta[j]) for j in range(1, n))
        return w

    @lru_cache(None)
    def site(u, x_v, label, i):
        g = B * ext(i - x_v * n, label) if i >= 0 and not i % n else 0
        if bot <= i // n <= m:
            g += sum(z * ext(j - x_v * n, label) for a_i, j, z in W[u] if i == a_i)
        return g

    # --- [1/4] Exact Parameters.lean walk conditions + 27,225 cone inequalities ---
    require(T[0][0][0] > 0 and sum(M[0][0] for M in T) == D_steps, "walk sum/pos")
    for b, M in enumerate(T):
        require(M[0][0] >= 0, "walk scalar nonneg")
        for ii in marked:
            for jj in marked:
                require(abs(M[ii][jj]) <= D_steps, "walk bound")
                require(M[ii][jj] == T[2 * r - b][jj][ii], "walk symmetry")
                if b in (0, 2 * r) and (ii, jj) != (0, 0):
                    require(M[ii][jj] == 0, "Parameters.lean walk edge aux zero")
    for t, e in it.product(marked, range(-r, r + 1)):
        require(ext(n * e, t) >= ext(n * (e - 1), t), "free monotonicity")
    cone_cnt = 0
    for u, x_v, v in it.product(flags, range(bot - r, m + r + 2), marked):
        prev = 0
        for t in range(bot, m + 2):
            row = [site(u, x_v, v, t * n + i) for i in marked]
            for label in marked:
                require(cone_fn(row[0] - prev, row, label) >= 0, "site cone")
                cone_cnt += 1
            prev = row[0]
    print(f"[UPPER] [1/4] Exact Parameters.lean walk + {cone_cnt:,} cone inequalities PASSED ({time.perf_counter()-t0:.2f}s) | speed={float(speed_q):.12f}, mu<={float(mu_q):.12f}", file=sys.stderr, flush=True)

    # --- [2/4] Exact 828 catalogue laws + rim_PP symmetry + rim_raw skew-symmetry ---
    cat_laws_exact = []
    cat_meta = []
    x15_laws_exact = []
    for x_out in range(-10, 16):
        u_list = [0] if x_out == 15 else list(flags)
        for u in u_list:
            for a in marked:
                vec = []
                prev = 0
                for t in range(-3, 23):
                    top = B * ext(n * (t - x_out), a) if t > 6 else site(u, x_out, a, n * t)
                    jump = top - prev
                    prev = top
                    tail = fact * A0 * jump
                    mass = []
                    for k in (2, 1):
                        val_k = site(u, x_out, a, n * t + k) if t in c["colors"] else 0
                        vv = fact * (A0 * val_k + theta[k] * jump)
                        w_m, rem = divmod(tail - vv, k + 1)
                        require(rem == 0 and w_m >= 0, "catalogue cone")
                        tail -= w_m
                        mass.append(w_m)
                    require(tail >= 0, "catalogue tail")
                    vec.extend((tail, mass[1], mass[0]))
                require(sum(vec) == M_CAT, "catalogue sum")
                if x_out == 15:
                    x15_laws_exact.append(vec)
                cat_laws_exact.append(vec)
                cat_meta.append((u, x_out, a))
    require(len(cat_laws_exact) == 828 and len(x15_laws_exact) == 3, "catalogue count")

    XA_PAIRS = [(xo, a) for xo in range(-10, 16) for a in marked]
    XA_MAP = {p: idx for idx, p in enumerate(XA_PAIRS)}
    JPA_OUTER_EX = {}
    for dhi, dh in enumerate(A_DHS):
        hi_l = max(0, dh)
        for xai, (xo, a) in enumerate(XA_PAIRS):
            j9 = apply_D_jump_int([ext(n * (hi_l - (dh + xo)) + o, a) for o in OFFS_A])
            if xo == 15:
                require(all(val == 0 for val in j9), "x_out=15 zero JPA")
            JPA_OUTER_EX[(dhi, xai)] = j9

    def apply_P_int_vec(vec_dict):
        out = Counter()
        for idx, val in vec_dict.items():
            if not val:
                continue
            t_in, l = divmod(idx, n)
            for b, M in enumerate(T):
                t_out = t_in - (r - b)
                for j in marked:
                    mjl = M[j][l]
                    if mjl:
                        out[t_out * n + j] += mjl * val
        return out

    def apply_U_k_int_vec(vec_dict, k):
        out = Counter()
        for idx, val in vec_dict.items():
            if not val or idx % n != 0:
                continue
            t_in = idx // n
            out[(t_in - k) * n] += val
            out[(t_in + k) * n] -= val
        return out

    def apply_K_int_vec(vec_dict, u):
        out = Counter()
        for idx, val in vec_dict.items():
            if not val:
                continue
            if idx >= 0 and idx % n == 0:
                out[idx] += B * val
        for i_w, j_w, wv in W[u]:
            vj = vec_dict.get(j_w, 0)
            if vj:
                out[i_w] += wv * vj
        return out

    PP_EX = []
    for u in flags:
        acc = Counter()
        for ki, wp in enumerate(rim_pp_int):
            if not wp:
                continue
            k = ki + 1
            for t in range(lo_ext, hi_ext + 1):
                for ch in marked:
                    col = t * n + ch
                    e = {col: 1}
                    v1 = apply_U_k_int_vec(apply_P_int_vec(apply_K_int_vec(e, u)), k)
                    v2 = apply_K_int_vec(apply_P_int_vec(apply_U_k_int_vec(e, k)), u)
                    for row in set(v1.keys()) | set(v2.keys()):
                        dv = -(v1.get(row, 0) - v2.get(row, 0))
                        if dv:
                            require(lo_ext <= row // n <= hi_ext, "PP_EX support")
                            acc[(row, col)] += wp * dv
        for (ii, jj), val in acc.items():
            require(acc.get((jj, ii), 0) == val, "PP_EX symmetry")
        PP_EX.append([(ii, jj, val) for (ii, jj), val in acc.items() if val])

    V_aux_dict = Counter()
    for ki, wr in enumerate(rim_raw_int):
        if not wr:
            continue
        s, j, l = RAW_SPECS[ki]
        for t in range(lo_ext, hi_ext + 1):
            if lo_ext <= t + s <= hi_ext:
                V_aux_dict[(n * t + j, n * (t + s) + l)] += wr
            if lo_ext <= t - s <= hi_ext:
                V_aux_dict[(n * t + l, n * (t - s) + j)] -= wr
    for (ii, jj), val in V_aux_dict.items():
        require(V_aux_dict.get((jj, ii), 0) == -val, "V_aux skew")

    RAW_L_EX = []
    RAW_R_EX = []
    for u in flags:
        mL = Counter()
        mR = Counter()
        for i_w, j_w, wv in W[u]:
            for (iv, jv), vv in V_aux_dict.items():
                if jv == i_w:
                    mL[(iv, j_w)] -= vv * wv
                if iv == j_w:
                    mR[(i_w, jv)] += wv * vv
        RAW_L_EX.append([(i, j, v) for (i, j), v in mL.items() if v])
        RAW_R_EX.append([(i, j, v) for (i, j), v in mR.items() if v])

    def live(u, k):
        return k == 0 or (0 < k < f_dep and not ((masks[u] >> (k - 1)) & 1))

    OP_T_LO = min(lo_ext, bot - len(A))
    OP_T_HI = max(hi_ext, m + cutoff)
    OP_C_LO = n * OP_T_LO
    OP_C_HI = n * (OP_T_HI + 1)
    N_OP = OP_C_HI - OP_C_LO
    M_T_LO = OP_T_LO - cutoff
    M_T_HI = OP_T_HI + cutoff
    M_C_LO = n * M_T_LO
    M_C_HI = n * (M_T_HI + 1)
    N_MC = M_C_HI - M_C_LO

    @lru_cache(None)
    def message(u, x_v, label):
        w = {i: site(u, x_v, label, i) for i in range(n * bot, n * (M_T_HI + r + 1))}
        table = Counter()
        for t in range(M_T_LO, M_T_HI + 1):
            for j in marked:
                val = sum(M[j][k] * w[(t + r - b) * n + k] for b, M in enumerate(T)
                          if t + r - b >= bot for k in marked if M[j][k])
                if val:
                    table[t * n + j] = val
        return table, {i: w.get(i, 0) for i in range(n * M_T_LO, n * (M_T_HI + 1))}

    @lru_cache(None)
    def side_op(u, v, d_signed):
        z = Counter()
        def arrive(i, rate):
            if i <= -f_dep or live(u, -i):
                return
            h = max(0, i)
            w_b = sum(1 << (j - 1) for j in range(1, f_dep) if h - j != i and not live(u, j - h))
            w_u = target[w_b]
            for j in range(h):
                z[j * n, j * n] += rate * S * B
            for a_i, b_i, cv in W[u]:
                z[a_i, b_i] += rate * S * cv
            for a_i, b_i, cv in W[w_u]:
                z[a_i + n * h, b_i + n * h] -= rate * S * cv
        for j in range(f_dep):
            if live(u, j):
                arrive(-j + 1, 2)
                arrive(-j - 1, 2)
            if live(v, j):
                arrive(d_signed - j, 4)
        for (i, j), w_y in zip(flux, Y[u]):
            z[i, j] += 4 * B * w_y
            z[j, i] -= 4 * B * w_y
        for k, w_a in enumerate(A, 1):
            for j in range(k):
                z[n * (j - k), n * j] -= B * w_a
                z[n * j, n * (j - k)] -= B * w_a
            for a_i, b_i, cv in W[u]:
                z[a_i - k * n, b_i] -= cv * w_a
                z[a_i, b_i - k * n] -= cv * w_a
                z[a_i + k * n, b_i] += cv * w_a
                z[a_i, b_i + k * n] += cv * w_a
        z_scaled = Counter({k_ij: val * D_steps for k_ij, val in z.items() if val})
        for i, j, val in PP_EX[u]:
            z_scaled[(i, j)] += val
        return [(i, j, y_v) for (i, j), y_v in z_scaled.items() if y_v]

    # --- [3/4] Vectorized dense tables for fast sound Higham screening ---
    inv_M = 1.0 / float(M_CAT)
    inv_S = 1.0 / float(SCALE_C)
    inv_A0D = 1.0 / float(A0 * D_steps)
    inv_A0 = 1.0 / float(A0)
    inv_BA0D = 1.0 / float(B * A0 * D_steps)
    inv_BA0D2 = 1.0 / float(B * A0 * D_steps * D_steps)
    inv_SBD = 1.0 / float(S * B * D_steps)
    inv_SB = 1.0 / float(S * B)

    cat_f = np.array([[v * inv_M for v in row] for row in cat_laws_exact], dtype=np.float64)

    # Greedy tight L1<=0.01 clustering of the 828 catalogue laws (exact partition, ~313 groups)
    _grps = []
    for _tid in range(828):
        _v = cat_f[_tid]
        _placed = False
        for _g in _grps:
            _nlo = np.minimum(_g[0], _v)
            _nhi = np.maximum(_g[1], _v)
            if float((_nhi - _nlo).sum()) <= 0.01:
                _g[0][:] = _nlo
                _g[1][:] = _nhi
                _g[2].append(_tid)
                _placed = True
                break
        if not _placed:
            _grps.append([_v.copy(), _v.copy(), [_tid]])
    NG = len(_grps)
    cat_g_mids = [_g[2] for _g in _grps]
    require(sum(len(m_g) for m_g in cat_g_mids) == 828 and len({t for m_g in cat_g_mids for t in m_g}) == 828, "cluster partition")
    cat_g_min = np.vstack([_g[0] for _g in _grps]) * (1.0 - ERR_ENV)
    cat_g_max = np.vstack([_g[1] for _g in _grps]) * (1.0 + ERR_ENV)

    perm_cat = np.array([t for m_g in cat_g_mids for t in m_g], dtype=np.int64)
    red_cat = np.cumsum([0] + [len(m_g) for m_g in cat_g_mids[:-1]])

    N_NEAR = len(A_DHS) * 828
    N_NG = len(A_DHS) * NG
    near_f = np.zeros((N_NEAR, N_Y), dtype=np.float64)
    near_g_min = np.zeros((N_NG, N_Y), dtype=np.float64)
    near_g_max = np.zeros((N_NG, N_Y), dtype=np.float64)
    near_g_mids = []
    near_sparse = []
    near_meta_full = []
    for dhi, dh in enumerate(A_DHS):
        c0 = 3 * (dh + X0_OFF)
        near_f[dhi * 828 : (dhi + 1) * 828, c0 : c0 + 78] = cat_f
        near_g_min[dhi * NG : (dhi + 1) * NG, c0 : c0 + 78] = cat_g_min
        near_g_max[dhi * NG : (dhi + 1) * NG, c0 : c0 + 78] = cat_g_max
        for m_g in cat_g_mids:
            near_g_mids.append([dhi * 828 + tid for tid in m_g])
        for tid, (u_n, xo, a) in enumerate(cat_meta):
            near_meta_full.append((dhi, u_n, XA_MAP[(xo, a)]))
            near_sparse.append([(c0 + j, v) for j, v in enumerate(cat_laws_exact[tid]) if v])

    # Precompute rank-9 Q tables for T2/T3: contiguous (828 x 9) per (u_host, dhi)
    JPA_outer_mat_f = {}
    for dhi in range(len(A_DHS)):
        for u_n in flags:
            tids_u = [tid for tid, (uu, _, _) in enumerate(cat_meta) if uu == u_n]
            JPA_outer_mat_f[(dhi, u_n)] = (
                np.array(tids_u, dtype=np.int64),
                np.array([[val * inv_A0D for val in JPA_OUTER_EX[(dhi, XA_MAP[(cat_meta[tid][1], cat_meta[tid][2])])]] for tid in tids_u], dtype=np.float64),
            )

    # Precompute rank-9 Q tables in cluster-permuted order for zero-copy C-level reduceat!
    Q_ind_f = {}
    Q_ind_tot = {}
    Q_perm_f = {}
    Q_perm_tot = {}
    for u_host in flags:
        for dhi, dh in enumerate(A_DHS):
            qf = np.empty((828, nOJ), dtype=np.float64)
            qa = np.empty((828, nOJ), dtype=np.float64)
            for u_n in flags:
                tids_u, pau_f = JPA_outer_mat_f[(dhi, u_n)]
                M_f = MJ_f[(-dh, u_n, u_host)]
                qf[tids_u] = -0.5 * (pau_f @ M_f)
                qa[tids_u] = 0.5 * (np.abs(pau_f) @ np.abs(M_f))
            Q_ind_f[(u_host, dhi)] = qf
            Q_ind_tot[(u_host, dhi)] = np.abs(qf) + qa
            Q_perm_f[(u_host, dhi)] = np.ascontiguousarray(qf[perm_cat])
            Q_perm_tot[(u_host, dhi)] = np.ascontiguousarray(Q_ind_tot[(u_host, dhi)][perm_cat])

    high_f = np.zeros((12, N_Y), dtype=np.float64)
    high_sparse = []
    idx_h = 0
    for h_eff in range(-1, D_A + 1):
        c0 = 3 * (h_eff + X0_OFF)
        for a in marked:
            vec = x15_laws_exact[a]
            high_f[idx_h, c0 : c0 + 78] = [v * inv_M for v in vec]
            high_sparse.append([(c0 + j, v) for j, v in enumerate(vec) if v])
            idx_h += 1
    high_f_lo = high_f * (1.0 - ERR_ENV)
    high_f_hi = high_f * (1.0 + ERR_ENV)

    def build_far_sparse(h_law, lid, n_len):
        vec = cat_laws_exact[lid]
        off = 3 * (h_law + X0_OFF)
        acc = {}
        for j, wv in enumerate(vec):
            if wv:
                p = off + j
                if p < 0:
                    acc[0] = acc.get(0, 0) + wv
                elif p < n_len:
                    acc[p] = acc.get(p, 0) + wv
        return list(acc.items())

    def screen_far_1d_g(vec_min_f, n_sh):
        pad = np.concatenate([np.full(75, vec_min_f[0]), vec_min_f, np.zeros(75)])
        s0 = pad.strides[0]
        win = np.lib.stride_tricks.as_strided(pad, shape=(n_sh, 78), strides=(3 * s0, s0))
        lb = cat_g_min @ np.maximum(win, 0.0).T + cat_g_max @ np.minimum(win, 0.0).T
        lb[:, H_ZERO_IDX - D_A : H_ZERO_IDX + D_A + 1] = 1e9
        return np.where(lb < 0.0)

    # All inputs X_ALL cover x_v in [X_MIN_A .. cutoff + hi_ext + 2*r] (73 steps -> 219 atoms!)
    X_ALL = list(it.product(range(X_MIN_A, cutoff + hi_ext + 2 * r + 1), marked))
    NX_MAX = len(X_ALL)

    def atom_val(i, x_v, label):
        pos, ch = divmod(i, n)
        return A0 * int(pos >= x_v) if not ch else (A0 * auxval(label, ch) - theta[ch]) if pos == x_v else 0

    # Precompute dense float64 PA_OP (NX_MAX, N_OP) and AT_OP (NX_MAX, N_OP)
    PA_OP_f = np.array([[ext(c - x_v * n, a) * inv_A0D for c in range(OP_C_LO, OP_C_HI)] for x_v, a in X_ALL], dtype=np.float64)
    PA_OP_abs = np.abs(PA_OP_f)
    AT_OP_f = np.array([[atom_val(c, x_v, a) * inv_A0 for c in range(OP_C_LO, OP_C_HI)] for x_v, a in X_ALL], dtype=np.float64)

    # Precompute raw + rim_raw dense float64 operator matrices per mask u: (N_OP, N_OP)
    Z_OP_f = []
    RL_OP_f = []
    RR_OP_f = []
    for u in flags:
        mz = np.zeros((N_OP, N_OP), dtype=np.float64)
        for (i, j), wz in zip(pairs, Z[u]):
            v_f = 4.0 * float(wz) / float(S)
            mz[i - OP_C_LO, j - OP_C_LO] += v_f
            mz[j - OP_C_LO, i - OP_C_LO] -= v_f
        Z_OP_f.append(mz)
        ml = np.zeros((N_OP, N_OP), dtype=np.float64)
        for i, j, val in RAW_L_EX[u]:
            ml[i - OP_C_LO, j - OP_C_LO] += float(val) * inv_SB
        RL_OP_f.append(ml)
        mr = np.zeros((N_OP, N_OP), dtype=np.float64)
        for i, j, val in RAW_R_EX[u]:
            mr[i - OP_C_LO, j - OP_C_LO] += float(val) * inv_SB
        RR_OP_f.append(mr)

    # Precompute dense PG_ALL[u], G_ALL[u] and their absolute values on [M_C_LO .. M_C_HI)
    MSG_EX = {}
    PG_F_ALL = {}
    PG_F_ABS = {}
    G_F_ALL = {}
    G_F_ABS = {}
    for u in flags:
        msg_u = [message(u, *x) for x in X_ALL]
        MSG_EX[u] = msg_u
        pg_arr = np.zeros((NX_MAX, N_MC), dtype=np.float64)
        g_arr = np.zeros((NX_MAX, N_MC), dtype=np.float64)
        for ix, (tb, gm) in enumerate(msg_u):
            for c_i, val in tb.items():
                if M_C_LO <= c_i < M_C_HI:
                    pg_arr[ix, c_i - M_C_LO] = float(val) * inv_BA0D2
            for c_i, val in gm.items():
                if val and M_C_LO <= c_i < M_C_HI:
                    g_arr[ix, c_i - M_C_LO] = float(val) * inv_BA0D
        PG_F_ALL[u] = pg_arr
        PG_F_ABS[u] = np.abs(pg_arr)
        G_F_ALL[u] = g_arr
        G_F_ABS[u] = np.abs(g_arr)

    # Precompute exact & float JPA_DIR for d in 0..D_A and D_JUMP_F
    JPA_DIR_EX = {
        d_s: [apply_D_jump_int([ext(n * (d_s - x[0]) + o, x[1]) for o in OFFS_A]) for x in X_ALL]
        for d_s in range(D_A + 1)
    }
    JPA_DIR_F = {
        d_s: np.array([[val * inv_A0D for val in row] for row in rows], dtype=np.float64)
        for d_s, rows in JPA_DIR_EX.items()
    }
    D_JUMP_F = np.zeros((9, 10), dtype=np.float64)
    for ri in range(5):
        D_JUMP_F[ri, SC_IDX[ri + 1]] = 1.0
        D_JUMP_F[ri, SC_IDX[ri]] = -1.0
    for ri, ai in enumerate(AX_IDX):
        D_JUMP_F[5 + ri, ai] = 1.0
    D_JUMP_ABS = np.abs(D_JUMP_F)

    # Precompute combined operator products per mask u (halves C_f + C_abs matmuls!)
    AT_RL_f = [AT_OP_f @ RL_OP_f[u] for u in flags]
    AT_RL_abs = [np.abs(AT_OP_f) @ np.abs(RL_OP_f[u]) for u in flags]
    UZ_f = [AT_OP_f @ Z_OP_f[u] + PA_OP_f @ RR_OP_f[u] for u in flags]
    UZ_abs = [np.abs(AT_OP_f) @ np.abs(Z_OP_f[u]) + PA_OP_abs @ np.abs(RR_OP_f[u]) for u in flags]

    @lru_cache(None)
    def rawside_ex(u, x_v, label):
        vals = Counter()
        for (i, j), w_z in zip(pairs, Z[u]):
            vals[j] += w_z * atom_val(i, x_v, label)
            vals[i] -= w_z * atom_val(j, x_v, label)
        return [(i, q_v * 4 * B * D_steps * D_steps) for i, q_v in vals.items() if q_v]

    @lru_cache(None)
    def rimraw_sides_ex(u, x_v, label):
        vL = Counter()
        vR = Counter()
        D2 = D_steps * D_steps
        for i, j, val in RAW_L_EX[u]:
            ai = atom_val(i, x_v, label)
            if ai:
                vL[j] += ai * val * D2
        for i, j, val in RAW_R_EX[u]:
            ei = ext(i - x_v * n, label)
            if ei:
                vR[j] += ei * val * D2
        return [(j, v) for j, v in vL.items() if v], [(j, v) for j, v in vR.items() if v]

    print(f"[UPPER] [3/4] Exact 828 laws ({NG} L1<=0.01 groups) ready ({time.perf_counter()-t0:.2f}s); checking all 2,486 blocks...", file=sys.stderr, flush=True)

    # --- [4/4] Verify ALL 2,486 blocks ---
    keys_all = [(0, u, v) for u in flags for v in range(u, n_masks)] + \
               [(d, u, v) for d in range(1, cutoff + 1) for u in flags for v in flags]
    require(len(keys_all) == 2486, "upper block count")

    total_exact = 0
    failures = 0
    worst_exact = 1e9
    worst_info = None
    M_CAT_SQ = M_CAT * M_CAT

    for key in keys_all:
        d, u, v = key
        nx = n * (N_Y_STEPS + d)

        # Build dense float64 side_op matrices M_L (N_OP, N_OP) and M_R (N_OP, N_OP)
        opL = side_op(u, v, d)
        opR = side_op(v, u, -d)
        ML_op = np.zeros((N_OP, N_OP), dtype=np.float64)
        for ii, jj, yv in opL:
            ML_op[ii - OP_C_LO, jj - OP_C_LO] += float(yv) * inv_SBD
        MR_op = np.zeros((N_OP, N_OP), dtype=np.float64)
        for ii, jj, yv in opR:
            MR_op[ii - OP_C_LO, jj - OP_C_LO] += float(yv) * inv_SBD

        # Slices in PG_F_ALL / G_F_ALL corresponding to OP_C_LO - n*d (for v) and OP_C_LO + n*d (for u)
        sl_v = slice(OP_C_LO - n * d - M_C_LO, OP_C_HI - n * d - M_C_LO)
        sl_u = slice(OP_C_LO + n * d - M_C_LO, OP_C_HI + n * d - M_C_LO)
        PG_v_sl = PG_F_ALL[v][:N_Y, sl_v]
        PG_v_abs = PG_F_ABS[v][:N_Y, sl_v]
        G_v_sl = G_F_ALL[v][:N_Y, sl_v]
        G_v_abs = G_F_ABS[v][:N_Y, sl_v]
        PG_u_sl = PG_F_ALL[u][:nx, sl_u]
        PG_u_abs = PG_F_ABS[u][:nx, sl_u]
        G_u_sl = G_F_ALL[u][:nx, sl_u]
        G_u_abs = G_F_ABS[u][:nx, sl_u]

        L_pg = PA_OP_f[:nx] @ ML_op + AT_RL_f[u][:nx]
        L_pg_a = PA_OP_abs[:nx] @ np.abs(ML_op) + AT_RL_abs[u][:nx]
        R_pg = PA_OP_f[:N_Y] @ MR_op + AT_RL_f[v][:N_Y]
        R_pg_a = PA_OP_abs[:N_Y] @ np.abs(MR_op) + AT_RL_abs[v][:N_Y]

        C_f = (
            L_pg @ PG_v_sl.T
            + PG_u_sl @ R_pg.T
            + UZ_f[u][:nx] @ G_v_sl.T
            + G_u_sl @ UZ_f[v][:N_Y].T
        )
        C_abs = (
            L_pg_a @ PG_v_abs.T
            + PG_u_abs @ R_pg_a.T
            + UZ_abs[u][:nx] @ G_v_abs.T
            + G_u_abs @ UZ_abs[v][:N_Y].T
        )

        if d <= D_A:
            Ms_f = 0.5 * (MJ_f[(d, u, v)] + MJ_f[(-d, v, u)].T)
            jx_f = JPA_DIR_F[d][:nx]
            jy_f = JPA_DIR_F[0][:N_Y]
            Ld_f = jx_f @ Ms_f
            Ld_a = np.abs(jx_f) @ np.abs(Ms_f)
            C_f += Ld_f @ jy_f.T
            C_abs += Ld_a @ np.abs(jy_f.T)

        # Build exact sound T2_g (N_NG x N_Y) and T3_g (N_NG x nx) directly via zero-copy reduceat!
        T2_g = None
        jpg_y_list = []
        if d <= 18:
            T2_g = np.empty((N_NG, N_Y), dtype=np.float64)
            for dhi, dh in enumerate(A_DHS):
                hi_l = max(0, dh)
                cols_y = [n * (hi_l - d) + o - M_C_LO for o in OFFS_A]
                yf = PG_F_ALL[v][:N_Y, cols_y] @ D_JUMP_F.T
                ya = PG_F_ABS[v][:N_Y, cols_y] @ D_JUMP_ABS.T
                y_tot = np.abs(yf) + ya
                jpg_y_list.append((yf, y_tot))
                t2_d = Q_perm_f[(u, dhi)] @ yf.T - (2.0 * ERR_F) * (Q_perm_tot[(u, dhi)] @ y_tot.T)
                T2_g[dhi * NG : (dhi + 1) * NG] = np.minimum.reduceat(t2_d, red_cat, axis=0)

        T3_g = np.empty((N_NG, nx), dtype=np.float64)
        jpg_x_list = []
        for dhi, dh_r in enumerate(A_DHS):
            hi_r = d + max(0, dh_r)
            cols_x = [n * hi_r + o - M_C_LO for o in OFFS_A]
            xf = PG_F_ALL[u][:nx, cols_x] @ D_JUMP_F.T
            xa = PG_F_ABS[u][:nx, cols_x] @ D_JUMP_ABS.T
            x_tot = np.abs(xf) + xa
            jpg_x_list.append((xf, x_tot))
            t3_d = Q_perm_f[(v, dhi)] @ xf.T - (2.0 * ERR_F) * (Q_perm_tot[(v, dhi)] @ x_tot.T)
            T3_g[dhi * NG : (dhi + 1) * NG] = np.minimum.reduceat(t3_d, red_cat, axis=0)

        C_lb = C_f - ERR_F * (np.abs(C_f) + C_abs)
        c_rmin = C_lb.min(axis=1)
        c_cmin = C_lb.min(axis=0)
        t2_gmin = min(0.0, float(T2_g.min())) if T2_g is not None else 0.0
        t3_gmin = min(0.0, float(T3_g.min()))
        if float(c_cmin.min()) + t2_gmin + t3_gmin >= 0.0:
            continue

        C_lb1 = C_lb - ERR_ENV * np.abs(C_lb)
        C_p = np.maximum(C_lb, 0.0)
        C_n = np.minimum(C_lb, 0.0)
        T3_g_N = T3_g[:, :N_Y]

        # On-demand 100% exact Python arbitrary-precision int row builders (cached per block!)
        C_row_ex = {}
        right_vecs_ex = [None]
        RA2_ex = {}
        RA3_ex = {}
        R_dir_ex = [None]
        MSG_X = MSG_EX[u]
        MSG_Y_v = MSG_EX[v]

        def get_C_row_exact(ix):
            if ix in C_row_ex:
                return C_row_ex[ix]
            if right_vecs_ex[0] is None:
                rvs = []
                for iy in range(N_Y):
                    y_v, b = X_ALL[iy]
                    vec = Counter()
                    for ii, jj, yv in opR:
                        vec[jj + n * d] += ext(ii - y_v * n, b) * yv
                    rvs.append([(k_i, yv) for k_i, yv in vec.items() if yv])
                right_vecs_ex[0] = rvs
            if d <= D_A and R_dir_ex[0] is None:
                Mp = MJ_int[(d, u, v)]
                Mm = MJ_int[(-d, v, u)]
                Ms = [[Mp[p][q] + Mm[q][p] for q in range(nOJ)] for p in range(nOJ)]
                jpa_y = JPA_DIR_EX[0]
                R_dir_ex[0] = [[sum(Ms[p][q] * jpa_y[iy][q] for q in range(nOJ)) for p in range(nOJ)] for iy in range(N_Y)]

            x_v, a = X_ALL[ix]
            vecL = Counter()
            for ii, jj, yv in opL:
                vecL[jj - n * d] += ext(ii - x_v * n, a) * yv
            lx = [(k_i, yv) for k_i, yv in vecL.items() if yv]
            A1, A2 = MSG_X[ix]
            Z1 = rawside_ex(u, x_v, a)
            rl1, rr1 = rimraw_sides_ex(u, x_v, a)
            rvs = right_vecs_ex[0]
            px_dir = JPA_DIR_EX[d][ix] if d <= D_A else None
            rdir = R_dir_ex[0]

            row_c = [0] * N_Y
            for iy in range(N_Y):
                y_v, b = X_ALL[iy]
                B1, B2 = MSG_Y_v[iy]
                Z2 = rawside_ex(v, y_v, b)
                rl2, rr2 = rimraw_sides_ex(v, y_v, b)
                w = sum(bv * B1[j] for j, bv in lx) + sum(bv * A1[j] for j, bv in rvs[iy])
                w += (sum(bv * B2[j - n * d] for j, bv in Z1) + sum(bv * A2[j + n * d] for j, bv in Z2)) * D_steps
                w += sum(bv * B1[j - n * d] for j, bv in rl1) + sum(bv * B2[j - n * d] for j, bv in rr1)
                w += sum(bv * A1[j + n * d] for j, bv in rl2) + sum(bv * A2[j + n * d] for j, bv in rr2)
                if d <= D_A:
                    sv = sum(px_dir[p] * rdir[iy][p] for p in range(nOJ))
                    if sv:
                        w += sv * DIR_MUL
                row_c[iy] = w
            C_row_ex[ix] = row_c
            return row_c

        def get_t2_exact_row(iL):
            if d > 18:
                return None
            dhi, u_n, xai = near_meta_full[iL]
            pau = JPA_OUTER_EX[(dhi, xai)]
            if not any(pau):
                return None
            rk = (dhi, u_n)
            if rk not in RA2_ex:
                dh = A_DHS[dhi]
                hi_l = max(0, dh)
                jpg_y = [apply_D_jump_int([MSG_Y_v[iy][0][n * (hi_l - d) + o] for o in OFFS_A]) for iy in range(N_Y)]
                MJ = MJ_int[(-dh, u_n, u)]
                RA2_ex[rk] = [[sum(MJ[p][q] * jpg_y[iy][q] for q in range(nOJ)) for p in range(nOJ)] for iy in range(N_Y)]
            ra = RA2_ex[rk]
            return [-T23_MUL * sum(pau[p] * ra[iy][p] for p in range(nOJ)) for iy in range(N_Y)]

        def get_t3_exact_row(iR):
            dhi, u_n, xai = near_meta_full[iR]
            pau = JPA_OUTER_EX[(dhi, xai)]
            if not any(pau):
                return None
            rk = (dhi, u_n)
            if rk not in RA3_ex:
                dh_r = A_DHS[dhi]
                hi_r = d + max(0, dh_r)
                jpg_x = [apply_D_jump_int([MSG_X[ix][0][n * hi_r + o] for o in OFFS_A]) for ix in range(nx)]
                MJ = MJ_int[(-dh_r, u_n, v)]
                RA3_ex[rk] = [[sum(MJ[p][q] * jpg_x[ix][q] for q in range(nOJ)) for p in range(nOJ)] for ix in range(nx)]
            ra = RA3_ex[rk]
            return [-T23_MUL * sum(pau[p] * ra[ix][p] for p in range(nOJ)) for ix in range(nx)]

        def exact_pair(sL_sp, t2_row, sR_sp, t3_row):
            val = 0
            for i, wi in sL_sp:
                row_i = get_C_row_exact(i)
                val += wi * sum(row_i[j] * wj for j, wj in sR_sp)
            if t2_row is not None:
                val += M_CAT * sum(t2_row[j] * wj for j, wj in sR_sp)
            if t3_row is not None:
                val += M_CAT * sum(wi * t3_row[i] for i, wi in sL_sp)
            return val

        def record_exact(val, info):
            nonlocal total_exact, failures, worst_exact, worst_info
            total_exact += 1
            r_val = val / (SCALE_C * M_CAT_SQ)
            if r_val < worst_exact:
                worst_exact = r_val
                worst_info = info
            if val < 0:
                failures += 1

        # On-demand individual-member expansion caches (only touched on the ~0-2 group hits/block!)
        NL_ind_cache = {}
        NR_ind_cache = {}
        T3_ind_cache = {}

        def get_NL_ind(ngL):
            if ngL not in NL_ind_cache:
                dhi, g = divmod(ngL, NG)
                tids = cat_g_mids[g]
                mL = near_g_mids[ngL]
                wL = near_f[mL]
                nl = wL @ C_lb1[:N_Y, :]
                if d <= 18:
                    yf, y_tot = jpg_y_list[dhi]
                    nl = nl + (Q_ind_f[(u, dhi)][tids] @ yf.T - (2.0 * ERR_F) * (Q_ind_tot[(u, dhi)][tids] @ y_tot.T))
                NL_ind_cache[ngL] = (mL, wL, nl - ERR_ENV * np.abs(nl))
            return NL_ind_cache[ngL]

        def get_T3_ind(ngR):
            if ngR not in T3_ind_cache:
                dhi, g = divmod(ngR, NG)
                tids = cat_g_mids[g]
                mR = near_g_mids[ngR]
                xf, x_tot = jpg_x_list[dhi]
                t3 = Q_ind_f[(v, dhi)][tids] @ xf.T - (2.0 * ERR_F) * (Q_ind_tot[(v, dhi)][tids] @ x_tot.T)
                t3_1n = t3[:, :N_Y] - ERR_ENV * np.abs(t3[:, :N_Y])
                T3_ind_cache[ngR] = (mR, t3, t3_1n)
            return T3_ind_cache[ngR]

        def get_NR_ind(ngR):
            if ngR not in NR_ind_cache:
                mR, t3, _ = get_T3_ind(ngR)
                wR = near_f[mR]
                nr = (C_lb1 @ wR.T).T + t3
                NR_ind_cache[ngR] = (mR, wR, nr - ERR_ENV * np.abs(nr))
            return NR_ind_cache[ngR]

        # Pre-filter active near groups (100% sound via near_g_min/max + T2_g/T3_g)
        t3_rmin_g = T3_g_N.min(axis=0)
        lb_T3_on_NL_g = near_g_min @ np.maximum(t3_rmin_g, 0.0) + near_g_max @ np.minimum(t3_rmin_g, 0.0)
        lb_NL_fast_g = (
            near_g_min @ np.maximum(c_rmin[:N_Y], 0.0)
            + near_g_max @ np.minimum(c_rmin[:N_Y], 0.0)
            + (T2_g.min(axis=1) if T2_g is not None else 0.0)
        )
        cand_NL_g = np.where(np.minimum(lb_NL_fast_g, lb_NL_fast_g + lb_T3_on_NL_g) < 0.0)[0]

        if T2_g is not None:
            t2_cmin_g = T2_g.min(axis=0)
            lb_T2_on_NR_g = near_g_min @ np.maximum(t2_cmin_g, 0.0) + near_g_max @ np.minimum(t2_cmin_g, 0.0)
        else:
            lb_T2_on_NR_g = np.zeros(N_NG, dtype=np.float64)
        lb_NR_fast_g = near_g_min @ np.maximum(c_cmin, 0.0) + near_g_max @ np.minimum(c_cmin, 0.0) + T3_g.min(axis=1)
        cand_NR_g = np.where(np.minimum(lb_NR_fast_g, lb_NR_fast_g + lb_T2_on_NR_g) < 0.0)[0]

        # Compute NL_g and NR_g using 78-col per-dhi slices (2x fewer FLOPs!)
        NL_g = None
        NL_g_rmin = None
        if len(cand_NL_g) > 0:
            NL_g = np.empty((len(cand_NL_g), N_Y), dtype=np.float64)
            for dhi_l in range(len(A_DHS)):
                lo_l = dhi_l * NG
                hi_l = lo_l + NG
                m_l = (cand_NL_g >= lo_l) & (cand_NL_g < hi_l)
                if not m_l.any():
                    continue
                tgs_l = cand_NL_g[m_l] - lo_l
                c0_l = 3 * (A_DHS[dhi_l] + X0_OFF)
                NL_g[m_l] = cat_g_min[tgs_l] @ C_p[c0_l : c0_l + 78, :] + cat_g_max[tgs_l] @ C_n[c0_l : c0_l + 78, :]
            if T2_g is not None:
                NL_g += T2_g[cand_NL_g]
            NL_g_rmin = NL_g.min(axis=1)

        NR_g = None
        NR_g_rmin = None
        if len(cand_NR_g) > 0:
            NR_g = np.empty((len(cand_NR_g), nx), dtype=np.float64)
            for dhi_r in range(len(A_DHS)):
                lo_r = dhi_r * NG
                hi_r = lo_r + NG
                m_r = (cand_NR_g >= lo_r) & (cand_NR_g < hi_r)
                if not m_r.any():
                    continue
                tgs_r = cand_NR_g[m_r] - lo_r
                c0_r = 3 * (A_DHS[dhi_r] + X0_OFF)
                NR_g[m_r] = (C_p[:, c0_r : c0_r + 78] @ cat_g_min[tgs_r].T + C_n[:, c0_r : c0_r + 78] @ cat_g_max[tgs_r].T).T
            NR_g += T3_g[cand_NR_g]
            NR_g_rmin = NR_g.min(axis=1)

        # 1) NN (78-col slices on BOTH left and right -> 2x faster than 159-col!)
        if NL_g is not None and NR_g is not None:
            sL_base = np.where(NL_g_rmin + lb_T3_on_NL_g[cand_NL_g] < 0.0)[0]
            sR_base = np.where(NR_g_rmin + lb_T2_on_NR_g[cand_NR_g] < 0.0)[0]
            if len(sL_base) > 0 and len(sR_base) > 0:
                idxL_base = cand_NL_g[sL_base]
                idxR_base = cand_NR_g[sR_base]
                NL_base = NL_g[sL_base]
                NL_base_p = np.maximum(NL_base, 0.0)
                NL_base_n = np.minimum(NL_base, 0.0)
                ngL_min = near_g_min[idxL_base]
                ngL_max = near_g_max[idxL_base]
                dhiL_of_base = idxL_base // NG
                tgL_of_base = idxL_base % NG
                for dhi_r in range(len(A_DHS)):
                    lo_r = dhi_r * NG
                    hi_r = lo_r + NG
                    m_r = (idxR_base >= lo_r) & (idxR_base < hi_r)
                    if not m_r.any():
                        continue
                    tgs_r = idxR_base[m_r] - lo_r
                    c0_r = 3 * (A_DHS[dhi_r] + X0_OFF)
                    t3_d = T3_g_N[lo_r + tgs_r]
                    t3_d_min = t3_d.min(axis=0)
                    keep_l = (
                        NL_base[:, c0_r : c0_r + 78].min(axis=1)
                        + ngL_min @ np.maximum(t3_d_min, 0.0)
                        + ngL_max @ np.minimum(t3_d_min, 0.0)
                    ) < 0.0
                    if not keep_l.any():
                        continue
                    idxL_k = idxL_base[keep_l]
                    dhiL_k = dhiL_of_base[keep_l]
                    tgL_k = tgL_of_base[keep_l]
                    NN_sub = (
                        NL_base_p[keep_l, c0_r : c0_r + 78] @ cat_g_min[tgs_r].T
                        + NL_base_n[keep_l, c0_r : c0_r + 78] @ cat_g_max[tgs_r].T
                    )
                    t3_dp = np.maximum(t3_d, 0.0)
                    t3_dn = np.minimum(t3_d, 0.0)
                    for dhi_l in range(len(A_DHS)):
                        ml_k = (dhiL_k == dhi_l)
                        if not ml_k.any():
                            continue
                        c0_l = 3 * (A_DHS[dhi_l] + X0_OFF)
                        tgs_l = tgL_k[ml_k]
                        NN_sub[ml_k] += (
                            cat_g_min[tgs_l] @ t3_dp[:, c0_l : c0_l + 78].T
                            + cat_g_max[tgs_l] @ t3_dn[:, c0_l : c0_l + 78].T
                        )
                    for a_l, a_r in zip(*np.where(NN_sub < 0.0)):
                        ngL = int(idxL_k[int(a_l)])
                        ngR = int(lo_r + tgs_r[int(a_r)])
                        mL, wL, nl1 = get_NL_ind(ngL)
                        mR, _, t3_1n = get_T3_ind(ngR)
                        wR = near_f[mR]
                        nn_ind = nl1 @ wR.T + wL @ t3_1n.T
                        for il_loc, ir_loc in zip(*np.where(nn_ind < 0.0)):
                            iL = mL[int(il_loc)]
                            iR = mR[int(ir_loc)]
                            record_exact(exact_pair(near_sparse[iL], get_t2_exact_row(iL), near_sparse[iR], get_t3_exact_row(iR)), (key, "NN", iL, iR))

        # 2) NB, NH, NF (tight L1<=0.01 groups + per-shift padded matmul)
        if NL_g is not None:
            sL = np.where(NL_g_rmin < 0.0)[0]
            if len(sL) > 0:
                M_nf = NL_g[sL]
                M_nf_p = np.maximum(M_nf, 0.0)
                M_nf_n = np.minimum(M_nf, 0.0)
                idxL = cand_NL_g[sL]
                for a_l in np.where(M_nf[:, 0] < 0.0)[0].tolist():
                    mL, _, nl1 = get_NL_ind(int(idxL[a_l]))
                    for loc_l in np.where(nl1[:, 0] < 0.0)[0].tolist():
                        iL = mL[loc_l]
                        record_exact(exact_pair(near_sparse[iL], get_t2_exact_row(iL), [(0, M_CAT)], None), (key, "NB", iL))
                NH_g = M_nf_p @ high_f_lo.T + M_nf_n @ high_f_hi.T
                for a_l, ir_h in zip(*np.where(NH_g < 0.0)):
                    mL, _, nl1 = get_NL_ind(int(idxL[int(a_l)]))
                    ih = int(ir_h)
                    for loc_l in np.where((nl1 @ high_f[ih]) < 0.0)[0].tolist():
                        iL = mL[loc_l]
                        record_exact(exact_pair(near_sparse[iL], get_t2_exact_row(iL), high_sparse[ih], None), (key, "NH", iL, ih))
                gs_R, sh_R = screen_far_1d_g(M_nf.min(axis=0), N_Y_STEPS + 25)
                if len(gs_R) > 0:
                    Mp_pad = np.hstack([np.repeat(M_nf_p[:, 0:1], 75, axis=1), M_nf_p, np.zeros((len(sL), 75), dtype=np.float64)])
                    Mn_pad = np.hstack([np.repeat(M_nf_n[:, 0:1], 75, axis=1), M_nf_n, np.zeros((len(sL), 75), dtype=np.float64)])
                    for sh_i in np.unique(sh_R).tolist():
                        gs_s = gs_R[sh_R == sh_i]
                        off = 3 * sh_i
                        nf_s = Mp_pad[:, off : off + 78] @ cat_g_min[gs_s].T + Mn_pad[:, off : off + 78] @ cat_g_max[gs_s].T
                        hl = sh_i - H_ZERO_IDX
                        for a_l, loc_r in zip(*np.where(nf_s < 0.0)):
                            mL, _, nl1 = get_NL_ind(int(idxL[int(a_l)]))
                            mR_tid = cat_g_mids[int(gs_s[int(loc_r)])]
                            pad_nl = np.hstack([np.repeat(nl1[:, 0:1], 75, axis=1), nl1, np.zeros((len(mL), 75), dtype=np.float64)])
                            nf_ind = pad_nl[:, off : off + 78] @ cat_f[mR_tid].T
                            for il_loc, ir_loc in zip(*np.where(nf_ind < 0.0)):
                                iL = mL[int(il_loc)]
                                lid = mR_tid[int(ir_loc)]
                                record_exact(exact_pair(near_sparse[iL], get_t2_exact_row(iL), build_far_sparse(hl, lid, N_Y), None), (key, "NF", iL, hl, lid))

        # 3) BN, HN, FN
        if NR_g is not None:
            sR = np.where(NR_g_rmin < 0.0)[0]
            if len(sR) > 0:
                M_fn = NR_g[sR]
                M_fn_p = np.maximum(M_fn, 0.0)
                M_fn_n = np.minimum(M_fn, 0.0)
                idxR = cand_NR_g[sR]
                for a_r in np.where(M_fn[:, 0] < 0.0)[0].tolist():
                    mR, _, nr1 = get_NR_ind(int(idxR[a_r]))
                    for loc_r in np.where(nr1[:, 0] < 0.0)[0].tolist():
                        iR = mR[loc_r]
                        record_exact(exact_pair([(0, M_CAT)], None, near_sparse[iR], get_t3_exact_row(iR)), (key, "BN", iR))
                HN_g = M_fn_p[:, :N_Y] @ high_f_lo.T + M_fn_n[:, :N_Y] @ high_f_hi.T
                for a_r, il_h in zip(*np.where(HN_g < 0.0)):
                    mR, _, nr1 = get_NR_ind(int(idxR[int(a_r)]))
                    ih = int(il_h)
                    for loc_r in np.where((nr1[:, :N_Y] @ high_f[ih]) < 0.0)[0].tolist():
                        iR = mR[loc_r]
                        record_exact(exact_pair(high_sparse[ih], None, near_sparse[iR], get_t3_exact_row(iR)), (key, "HN", ih, iR))
                gs_L, sh_L = screen_far_1d_g(M_fn.min(axis=0), N_Y_STEPS + d + 25)
                if len(gs_L) > 0:
                    Mp_pad = np.hstack([np.repeat(M_fn_p[:, 0:1], 75, axis=1), M_fn_p, np.zeros((len(sR), 75), dtype=np.float64)])
                    Mn_pad = np.hstack([np.repeat(M_fn_n[:, 0:1], 75, axis=1), M_fn_n, np.zeros((len(sR), 75), dtype=np.float64)])
                    for sh_i in np.unique(sh_L).tolist():
                        gs_s = gs_L[sh_L == sh_i]
                        off = 3 * sh_i
                        fn_s = cat_g_min[gs_s] @ Mp_pad[:, off : off + 78].T + cat_g_max[gs_s] @ Mn_pad[:, off : off + 78].T
                        hl = sh_i - H_ZERO_IDX
                        for loc_l, a_r in zip(*np.where(fn_s < 0.0)):
                            mL_tid = cat_g_mids[int(gs_s[int(loc_l)])]
                            mR, _, nr1 = get_NR_ind(int(idxR[int(a_r)]))
                            pad_nr = np.hstack([np.repeat(nr1[:, 0:1], 75, axis=1), nr1, np.zeros((len(mR), 75), dtype=np.float64)])
                            fn_ind = cat_f[mL_tid] @ pad_nr[:, off : off + 78].T
                            for il_loc, ir_loc in zip(*np.where(fn_ind < 0.0)):
                                lid = mL_tid[int(il_loc)]
                                iR = mR[int(ir_loc)]
                                record_exact(exact_pair(build_far_sparse(hl, lid, nx), None, near_sparse[iR], get_t3_exact_row(iR)), (key, "FN", hl, lid, iR))

        # 4) FB, FH, FF (bidirectional smaller-side per-shift padded matmul on tight L1<=0.01 groups!)
        if float(c_cmin.min()) < 0.0:
            # {Blank, High} x {Blank, High}
            bh_L_rows = [C_lb1[0:1, :]]
            bh_L_meta = [("blank",)]
            HC = high_f @ C_lb1[:N_Y, :]
            HC1 = HC - ERR_ENV * np.abs(HC)
            act_HL = np.where(HC1.min(axis=1) < 0.0)[0]
            if len(act_HL) > 0:
                bh_L_rows.append(HC1[act_HL])
                for ih in act_HL.tolist():
                    bh_L_meta.append(("high", ih))
            M_bh_L = np.vstack(bh_L_rows)

            def sp_bh(item):
                return [(0, M_CAT)] if item[0] == "blank" else high_sparse[item[1]]

            for il in np.where(M_bh_L[:, 0] < 0.0)[0].tolist():
                record_exact(exact_pair(sp_bh(bh_L_meta[il]), None, [(0, M_CAT)], None), (key, "BH_B", bh_L_meta[il]))
            for il, ir_h in zip(*np.where((M_bh_L @ high_f.T) < 0.0)):
                record_exact(exact_pair(sp_bh(bh_L_meta[int(il)]), None, high_sparse[int(ir_h)], None), (key, "BH_H", bh_L_meta[int(il)], int(ir_h)))

            gs_L0, sh_L0 = screen_far_1d_g(c_rmin, N_Y_STEPS + d + 25)
            gs_R0, sh_R0 = screen_far_1d_g(c_cmin, N_Y_STEPS + 25)

            # {Blank, High} x Far_R
            if len(gs_R0) > 0 and float(M_bh_L.min()) < 0.0:
                gs_R1, sh_R1 = screen_far_1d_g(M_bh_L.min(axis=0), N_Y_STEPS + 25)
                if len(gs_R1) > 0:
                    Mp = np.maximum(M_bh_L, 0.0)
                    Mn = np.minimum(M_bh_L, 0.0)
                    Mp_pad = np.hstack([np.repeat(Mp[:, 0:1], 75, axis=1), Mp, np.zeros((M_bh_L.shape[0], 75), dtype=np.float64)])
                    Mn_pad = np.hstack([np.repeat(Mn[:, 0:1], 75, axis=1), Mn, np.zeros((M_bh_L.shape[0], 75), dtype=np.float64)])
                    M_raw_pad = np.hstack([np.repeat(M_bh_L[:, 0:1], 75, axis=1), M_bh_L, np.zeros((M_bh_L.shape[0], 75), dtype=np.float64)])
                    for sh_i in np.unique(sh_R1).tolist():
                        gs_s = gs_R1[sh_R1 == sh_i]
                        off = 3 * sh_i
                        res = Mp_pad[:, off : off + 78] @ cat_g_min[gs_s].T + Mn_pad[:, off : off + 78] @ cat_g_max[gs_s].T
                        hl = sh_i - H_ZERO_IDX
                        for il, loc_r in zip(*np.where(res < 0.0)):
                            mR_tid = cat_g_mids[int(gs_s[int(loc_r)])]
                            ind_r = M_raw_pad[int(il), off : off + 78] @ cat_f[mR_tid].T
                            for ir_loc in np.where(ind_r < 0.0)[0].tolist():
                                lid = mR_tid[ir_loc]
                                record_exact(exact_pair(sp_bh(bh_L_meta[int(il)]), None, build_far_sparse(hl, lid, N_Y), None), (key, "BH_F", bh_L_meta[int(il)], hl, lid))

            # Far_L x {Blank, High}
            if len(gs_L0) > 0:
                CH_R = np.hstack([C_lb1[:, 0:1], C_lb1 @ high_f.T])
                CH_R1 = CH_R - ERR_ENV * np.abs(CH_R)
                if float(CH_R1.min()) < 0.0:
                    gs_L1, sh_L1 = screen_far_1d_g(CH_R1.min(axis=1), N_Y_STEPS + d + 25)
                    if len(gs_L1) > 0:
                        Cp = np.maximum(CH_R1, 0.0)
                        Cn = np.minimum(CH_R1, 0.0)
                        Cp_pad = np.vstack([np.repeat(Cp[0:1, :], 75, axis=0), Cp, np.zeros((75, CH_R1.shape[1]), dtype=np.float64)])
                        Cn_pad = np.vstack([np.repeat(Cn[0:1, :], 75, axis=0), Cn, np.zeros((75, CH_R1.shape[1]), dtype=np.float64)])
                        Cr_pad = np.vstack([np.repeat(CH_R1[0:1, :], 75, axis=0), CH_R1, np.zeros((75, CH_R1.shape[1]), dtype=np.float64)])
                        for sh_i in np.unique(sh_L1).tolist():
                            gs_s = gs_L1[sh_L1 == sh_i]
                            off = 3 * sh_i
                            res = cat_g_min[gs_s] @ Cp_pad[off : off + 78, :] + cat_g_max[gs_s] @ Cn_pad[off : off + 78, :]
                            hl = sh_i - H_ZERO_IDX
                            for loc_l, ic_r in zip(*np.where(res < 0.0)):
                                mL_tid = cat_g_mids[int(gs_s[int(loc_l)])]
                                ind_l = cat_f[mL_tid] @ Cr_pad[off : off + 78, int(ic_r)]
                                sp_r = [(0, M_CAT)] if int(ic_r) == 0 else high_sparse[int(ic_r) - 1]
                                for il_loc in np.where(ind_l < 0.0)[0].tolist():
                                    lid = mL_tid[il_loc]
                                    record_exact(exact_pair(build_far_sparse(hl, lid, nx), None, sp_r, None), (key, "F_BH", hl, lid, int(ic_r)))

            # Far_L x Far_R: always expand the side with fewer 1D group survivors first!
            if len(gs_L0) > 0 and len(gs_R0) > 0:
                C_pad_v64 = None

                def expand_ff_group(off_l, hl, g_l, off_r, hr, g_r):
                    nonlocal C_pad_v64
                    if C_pad_v64 is None:
                        C_pad_v64 = np.vstack([np.repeat(C_lb1[0:1, :], 75, axis=0), C_lb1, np.zeros((75, N_Y), dtype=np.float64)])
                    mL_tid = cat_g_mids[g_l]
                    mR_tid = cat_g_mids[g_r]
                    lc = cat_f[mL_tid] @ C_pad_v64[off_l : off_l + 78, :]
                    lc1 = lc - ERR_ENV * np.abs(lc)
                    l_pad = np.hstack([np.repeat(lc1[:, 0:1], 75, axis=1), lc1, np.zeros((len(mL_tid), 75), dtype=np.float64)])
                    ff_ind = l_pad[:, off_r : off_r + 78] @ cat_f[mR_tid].T
                    for il_loc, ir_loc in zip(*np.where(ff_ind < 0.0)):
                        lid_l = mL_tid[int(il_loc)]
                        lid_r = mR_tid[int(ir_loc)]
                        record_exact(exact_pair(build_far_sparse(hl, lid_l, nx), None, build_far_sparse(hr, lid_r, N_Y), None), (key, "FF", hl, lid_l, hr, lid_r))

                if len(gs_R0) <= len(gs_L0):
                    Cp_h = np.hstack([np.repeat(C_p[:, 0:1], 75, axis=1), C_p, np.zeros((nx, 75), dtype=np.float64)])
                    Cn_h = np.hstack([np.repeat(C_n[:, 0:1], 75, axis=1), C_n, np.zeros((nx, 75), dtype=np.float64)])
                    r_cols = []
                    r_meta = []
                    for sh_i in np.unique(sh_R0).tolist():
                        gs_s = gs_R0[sh_R0 == sh_i]
                        off = 3 * sh_i
                        rc = Cp_h[:, off : off + 78] @ cat_g_min[gs_s].T + Cn_h[:, off : off + 78] @ cat_g_max[gs_s].T
                        keep = np.where(rc.min(axis=0) < 0.0)[0]
                        if len(keep) > 0:
                            r_cols.append(rc[:, keep])
                            hr = sh_i - H_ZERO_IDX
                            for kk in keep.tolist():
                                r_meta.append((off, hr, int(gs_s[kk])))
                    if r_cols:
                        M_R = np.hstack(r_cols)
                        gs_L2, sh_L2 = screen_far_1d_g(M_R.min(axis=1), N_Y_STEPS + d + 25)
                        if len(gs_L2) > 0:
                            Mp = np.maximum(M_R, 0.0)
                            Mn = np.minimum(M_R, 0.0)
                            Mp_pad = np.vstack([np.repeat(Mp[0:1, :], 75, axis=0), Mp, np.zeros((75, M_R.shape[1]), dtype=np.float64)])
                            Mn_pad = np.vstack([np.repeat(Mn[0:1, :], 75, axis=0), Mn, np.zeros((75, M_R.shape[1]), dtype=np.float64)])
                            for sh_i in np.unique(sh_L2).tolist():
                                gs_s = gs_L2[sh_L2 == sh_i]
                                off_l = 3 * sh_i
                                ff = cat_g_min[gs_s] @ Mp_pad[off_l : off_l + 78, :] + cat_g_max[gs_s] @ Mn_pad[off_l : off_l + 78, :]
                                hl = sh_i - H_ZERO_IDX
                                for loc_l, ir in zip(*np.where(ff < 0.0)):
                                    off_r, hr, g_r = r_meta[int(ir)]
                                    expand_ff_group(off_l, hl, int(gs_s[int(loc_l)]), off_r, hr, g_r)
                else:
                    Cp_v = np.vstack([np.repeat(C_p[0:1, :], 75, axis=0), C_p, np.zeros((75, N_Y), dtype=np.float64)])
                    Cn_v = np.vstack([np.repeat(C_n[0:1, :], 75, axis=0), C_n, np.zeros((75, N_Y), dtype=np.float64)])
                    l_rows = []
                    l_meta = []
                    for sh_i in np.unique(sh_L0).tolist():
                        gs_s = gs_L0[sh_L0 == sh_i]
                        off = 3 * sh_i
                        lc = cat_g_min[gs_s] @ Cp_v[off : off + 78, :] + cat_g_max[gs_s] @ Cn_v[off : off + 78, :]
                        keep = np.where(lc.min(axis=1) < 0.0)[0]
                        if len(keep) > 0:
                            l_rows.append(lc[keep])
                            hl = sh_i - H_ZERO_IDX
                            for kk in keep.tolist():
                                l_meta.append((off, hl, int(gs_s[kk])))
                    if l_rows:
                        M_L = np.vstack(l_rows)
                        gs_R2, sh_R2 = screen_far_1d_g(M_L.min(axis=0), N_Y_STEPS + 25)
                        if len(gs_R2) > 0:
                            Mp = np.maximum(M_L, 0.0)
                            Mn = np.minimum(M_L, 0.0)
                            Mp_pad = np.hstack([np.repeat(Mp[:, 0:1], 75, axis=1), Mp, np.zeros((M_L.shape[0], 75), dtype=np.float64)])
                            Mn_pad = np.hstack([np.repeat(Mn[:, 0:1], 75, axis=1), Mn, np.zeros((M_L.shape[0], 75), dtype=np.float64)])
                            for sh_i in np.unique(sh_R2).tolist():
                                gs_s = gs_R2[sh_R2 == sh_i]
                                off_r = 3 * sh_i
                                ff = Mp_pad[:, off_r : off_r + 78] @ cat_g_min[gs_s].T + Mn_pad[:, off_r : off_r + 78] @ cat_g_max[gs_s].T
                                hr = sh_i - H_ZERO_IDX
                                for il, loc_r in zip(*np.where(ff < 0.0)):
                                    off_l, hl, g_l = l_meta[int(il)]
                                    expand_ff_group(off_l, hl, g_l, off_r, hr, int(gs_s[int(loc_r)]))

    require(failures == 0, f"UPPER certification failed with {failures} violations (worst={worst_exact:+.3e} at {worst_info})")
    print(f"[UPPER] [4/4] ALL 2,486/2,486 blocks PASSED in {time.perf_counter()-t0:.2f}s | exact_evals={total_exact:,} | worst={worst_exact:+.3e} | mu <= {float(mu_q):.12f}", file=sys.stderr, flush=True)
    return mu_q


def main():
    t_start = time.perf_counter()
    lo_q = verify_lower(_decode(LOWER_PAYLOAD_B85))
    gc.collect()
    hi_q = verify_upper(_decode(UPPER_PAYLOAD_B85))
    require(lo_q < hi_q, "empty interval")
    print(f"[DONE] Certified exact enclosure [{float(lo_q):.12f}, {float(hi_q):.12f}] in {time.perf_counter()-t_start:.2f}s", file=sys.stderr, flush=True)
    print(json.dumps({"interval": [f"{lo_q.numerator}/{lo_q.denominator}", f"{hi_q.numerator}/{hi_q.denominator}"]}))


if __name__ == "__main__":
    main()
