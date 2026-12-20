"""Standalone exact-arithmetic double-bound certifier for the axial time constant
of rate-one exponential first-passage percolation on Z^2 (Eden / Richardson model).

Builds directly on PR #1184 (s-d-h-3) and upstream #584/#735/#1077/#1145.
Keeps PR #1184's exact lower-bound payload untouched and upgrades the upper-bound
mask-bit symplectic bond flux (ML/MR) from 5x5 on CORE_DHS=[-1,0,1] to full 9x9
across all dh in [-2..2], strictly improving the certified upper endpoint from
100000000000000000/244506386786418781 (~0.408987271516) down to:

  mu(e_1) <= 20000000000000000/48901332882605817 (~0.408986807129)

Certified lower endpoint (unchanged from PR #1184):
  mu(e_1) >= 1863520664353252602576328142718996111826150 /
             4653660349536068961170561156021785991104881 (~0.400441915478)

All non-pruned contacts across all 113 lower-bound and 2,486 upper-bound blocks are
evaluated in exact arbitrary-precision Python int/Fraction arithmetic with sound
Higham IEEE-754 interval screening. Rejects python -O.
"""
if not __debug__:
    raise SystemExit(1)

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
UPPER_PAYLOAD_B85 = "c-n;BTaGkKb|vPy)UzkxS2K4GKojUkq93Rh1vS(H8%;JOK$F-0mc^<1!z}^vS|?9tgqxe$zOJ?Q|NFQ9>tFu;|NQsA{nJ0+%d>3jvTe(@FWa$f=dxYPx|~b<&rAK*|M)-u(|`Gw|Mstc`=@RF<G+@_{jdM^U;O#H{G9uJE<f9o|GJN7-H!Up|LtG@`+xi&fBUDae)He{<3IlG|N7fM{T$2R{{27x^}qYGfBxrlU+YiS^Lp<3w)H<R^-+KR|N0OAyzNi@_qCqu;SrC$p6sXfda!@qkF%|9sgJnsefhc0cI@@zpZ&Pbb>Eib-uk-LW3|0M?HM0;UG;J6+KzkQJ@R^8wf60~xBAz|b+o(JPw(})_GLfzr~7$*gzu`)YWLOdXQ}_w_bZ>+p0gkIo9A`*$7i+cxUcJ|XFi_g=YHB%|I^O>v9O=#>3d)6f49A!dAs^`p3lAZzP06Odwte<ZRdR+<7?~X^meZGsUGX9pYQEFTJ6x@+nzV@9CsdM?^l1$^=kcCuUbX(7JB{bqpiK3<k;_Rd(NYu?XI`6{PX#2{kmJb>K&g;?b+S0TBIkcgHSK#?%PoxaphTR<?CHLR<G#tEbD!5_kL`x)=+<Z-)q~q)~`Jeb8lzco_+82D|@d~b=NBPd##n#^VyX1IL^CX{B_oM-Ssz5>$SSQcFoIP>Ww~6y|wy<UVDDj+G?lI>%Lp}Jok3h($1?r{j7uW+@5y7>W`Ots9xW5)G^sV+kV$S`+#e`{LAI65851*J=?X^p;?dmqqQEO-<Q|3w^mD7>oL}KtJ6@ga;-%^^|Lx?^*)cSpJ%<Zd*8NwY*(u<Tvz+w>W%MpOl}9I-N&`mDXFikE!gYT<f)FkwtcJDa(dDAmb&lg$8}$O?Q4C)c|Ucw>b%_NeL0Em-`KL_hqcsW)V|d=jh{THm-_mI?|)y1b#1Nh_v3!-zrU&XYj~~FIeNXz_lx>^4da4-z3ca@{N+u(kJIa{d>@ATgZFWJ9i~4|OE&KNFn%AlUyjrJs(s(2@2gV3|GJ6aH|_f-d7AHw`nrnqReKqrw}tuBgm^PA`}A#rzD!JR*&pWX+dj<(=w(~~ZcK;m%zI{S|FW(hTbgHLe?R8-Puu!!{6F^oFZ=Ef;|@L!V3_-us@^{C;M@5B|N5KqS^xfD|KneO^L8JX=U)%!RgYhrcAjp_>0;FTuX9~XJL)9$vO>qT_3iPD&Q(3iRu9vzeRFZxoOagYdU?$H^TwiV`&s9{&PZLSx(7eK*Rwu%ox|s<HCuY^MV+l{tz+Exwp>pggtNA%{yUzmIaNm;kvb;4;<-L|U+>zi`uXa-?RUMHzSW0p>$BYT&BuB_>r+O0^M=-|dnNDX{A@>^o1<>ZReOA#97-9FwQh-5yw-*vTz_k8{k%eeWp~%=r1kpP`i$k=*0a~quG3lPwJojo?b@#6TI(1*b&Gl(x;i;^H_!U+xU6%l!`aI~)%7oX)oo_I?t1e*HhHhBw%4<}fOTo|8}(gvX6k=?Zr9nbIv;hF>Lo76^Bn8i>r&*XOndZR(+>-EZp~@Bj}b7`rrr0mv61CA>!#L0FN0Ipq0U_|TYI=Ad6y>>URSX0Lj84P9r{%lrq!9g4<?4Ws9mp{-8@=d?K<am0{DZ*F5Gvyg{@vv8I8K6Wpe83)jwTzSMJNx-A=jFP(QfqcJE6qwbp%IWocqj-Y4(9Q`4$yv$uLP_2$dT)Wi6V`hQ2?*`>9-NbO!3p)wcs(MSEtQoDHY7|&D7t%oh6TyMEva6jw#v^t{9^vRU2b&uDh9QA(JnJRY@i?O;xwU^hm*5BPv+4(X#YZ>i2%=InTC5qwj&fOa>cUQiK<*!Hf5xM%`SL%HP-@7$0>!-G-me%juqjE~Sn6K_sEwMhQR#B#Jxz2is{j8T*OYHT-+T~h#`BILgt_aIhX1jb*nYj9meQgz@l((;aZe>=E@=1QBw!9A8)*G|A?)*}j`ntpA59>bL*R8g-o|<2?+H!f`W%=WHikHE7->~;#eDB%3wCyNQS37hcy^iF^g47GETglGX`6$cYdp)PHpxjdJMy;f*Oqujne_3CDTUwpma*nlo&h(yhe(iisz20(DWwx%eUR&)<MKf1j+QTuf%{qH|)B1V6j(*q6Ew4}pDaZJ24&Mf3x@*&!{B7r^<yAPq^&et|vUqhw%eLFA=jNccdaPKUiU{hQJms2h&Z#z`zO)WsZF#JB{X-qHg9R>Y%YBqJ=^}&r;78oBv0C*k<xVTkxY?;P?dyn<UY35cj<X?|FWh`Af7!cvZFNKibM>bq0;)e)>kO5@Z)Yr0MO)=`);p%M!Yr=oxt+p_1fO2_DeK?alvOZR=RxFB2jHspY;`ub^*Ef1I>5Ewmmixf|70X5TQc3Z=}f-2Y+6;hj0!62u$`^dYL2|q!z-zM5X6>|sl=<6bo=B>aMHw!KfTOX{fCtmsbf?xzMM{3-LoF1yheGK`gip@eDMgvzTNcX*d`w^naW?x$$aPLQ~Arz%}cBp!3yhyxEnV^TnDlO0TEu^*Un_Ip7mbq^*^-%b;ep<=(En?CGxHZ@(Z;I*On*WMmq8iM<x$GIlIXxOlI>J%ktahn@;F&JNe5p%c|^qectBH=C{gxmdU7~qJC}dNs8)C);l|ymO82R(8nh9t`KW|a-YAVu6LO7cIa=n_jU|#!}+o+)76^~=(KgynkrJh+>PeZ>kcKBsa&rtXq}VVsrtxDMb&$@lq>!WCEsz^J3@K;@wcaYyMk{^`E5yFmu)(OudR8lLX=;zP`$i5H}xvqwa>!JZJf!O{vH>9#gAWM)>kC*<*2{h*guT?p9b*TK)kNa_gVUW>)(&MFynP%dBZXh+b5;}ku6@eHDwQLrQH7GXw<GZ=cGcMdaA9WLn(BfxeA-grqu1M_tWcxt|Y0vPuZI?%)QcqGS~9Nx;T%#uU1ordXpU1&Q|WQs3TOIDcJJ4$5NhD?j>n{SoB9GUu(MD^HvX0E4~#S_B$Ev>Q>Yu%iGu5_d3<RxdV06>n+sVs1=Uzc3RHGb=IYAV%JN2TUWiZYSB((Wa^}Dvdnr-^&;<>x4LItg=6zkY<At1I?}E7YjgU`2$jvLNTPO1u246#g5+`%Wv^<tg&*ae>$l1z*CuQ!a@9K&bd|-b_g81Ll4*s8O1F3U6|d#<x2M%hYV1~h`{v@`!uVc)-c$H_Z_%`*R8V5}RXr}RvwWkB+*7r(8MPc6P%p9k<0IYXhW2{>DUH;3H=nuJ1+15$##mOX3}1!C4(56Hd~Lbca$NQ4q9*lXQAB-~<6gVxT$hj86=dp)_PZ@dZ0UBp!&lM`d3$|vMKBd|RoGg#ugqXSQVy6--@IGzwW$cyZ`O_3QU+OS4Pv4G@S7(CROYRYYk5z0cCF*oWk9vV^<o*F%5m&v-88<acDjs>=&(*yxd&loJ-HWE|FII`G8j$CwtS8<UTtdqpbVd?!!Crb)pj9R9hp_7t0L~R3#IB?)VJ!6j*`ghV$CP<y>Zjp4yNF&-{0LOL2a2Ug{)elvml;eD!sz`MYWuDT<IhBv`$q;h3rn3Pm~#6y((ohb+x)(bpZBMDC^31?|eHsoH`m6m+rNsdggL0M;0ues3=NRr&6%;Xk`VJ8504#?Z$M?=3_bS+`PQnwz_sUzuqhts+dym`SMchEnP}NwMX^#4=<uTM@0*Z{H}h~rG9mv>SO9swpCrL4sK7CO0}a&k;+6rsR>lfSYK2py3YHR216MFZ>a2Zc}^=9bfv79VDDua--cwqchk}QW&7s!{cu1ctFo)D-WR*B3Mk+$o4S?TFN39WSvzRmj6mf*wO}VlSxq`{JFuJhp)!jnwScDjT34Da6P)zK>Q}w8HMb^SOxiLT{n<#)CgqoFH=oUU^QOg>jX3Mw-%gsVvFzniS<qWl(?va%23X0_6l*<AZQ{-J9zx%q%18YLCsh}{KC~@$Ok0`jBYE`V{njUx9h0=YJlbsk-^TK7Po^99K9Tc=z1Os{v=zZ!PC|JS0a0DpdWM}{b#d!Qbv7$qs(9<FmDJTtntL%jWv|XUEoH{bPCKi$&)%O3M(1S3l-uZCy*>8i-zH};8_db1{Br5$Q#tS4yvBOno7A?xu1tZp$|7hhH&F`|hBnzl8CzLm8C?lKTe*p)#2NypMc<;XW<_s38Os!v%szZ}cyF&To6X<s%5?Ll)A`Fb{<1_#JEu|(QA{MU)w8KEwAOZ9cR3kV{W_<Tk$TwrTrGk}BDt#jzap=9l=61yZ>RV63A4p~nUv|)&4=^7Z_}C{#<4!I_FcmyC%nS(r;gQrJWl6PKd*aM{-r)B1*LxklwX0@J3x6m@wbnAdw_2X`E5a7m+XD~-aGSNL(-M9xXK#!k}DJW`?6X+;hy;E6C3{{fcy%vzG9Fs|NP~;{;=$Sn7wbS@O4|hPto_={(i_LDiy3=<>1Qp*QSrQTJ1%p_)_osfG5Y|(POD>?x@q!wM=duq598z%Jco?5X6G@JFH7x3$4kdgYMyGm37DJP3iJpYeiG_78C{R_m;a-qh!@}wyq@3W!TEH)C*Ws4yezOX_gT$uajnG1uT~WYOO0hiAw9#o$8=eqFi>V-ax(a3gxW2_IgvDJx7E1wVe8@dLi4cr&6z83Za~Ns|o3@`N4YW-RbVuTbHKytCDPIeoJA#^7@JsB)An)9M-s(bFF>jgw{2Ssy{hZ0?PHAsS7sO^^zf%E7Cz*mAmQ(<y7i|<u+UzkG1H#&Qd*U#o!+7I@QzbY}CK1t8PJhl;y`(mBmWgM;ZQmo8HT+>#o$Q7+uS#h*j6&sqd+GS5CD~Ncp*n|MHA=;|_OjuLseL;_&M)7i&=`QSGZe@-?-D`W#N8zOKjLmX)fnICPh_a?7mg%htKQ)rmIWTA6V#yL}$X`_vsA;JT5gGqa__Uhd>R$|x?f^!~W#cbeI+6F6_!w6d}dH@C0XtfTuQj;YK>)LYl$Vz2jjf_mgSUA3~hBlRlED3x=o$I;l;LcRnK8aMTYI-Zpk)SExnT`sirE#2%*liZ&#{#^UF3^C7HQB|3w@?vF4*NUyu9IS&|Mz&%s#mMDmVe2UM(Gz@KulHG;_iS2OJ>e=`s@qrQ?-_-l+M7d#)>)}|Ksl#gYPo@0NHWR_aVz~{I8U)vvZ~r77=_A|)-wJKX621cZpEON63kO?sElewBlXN`YIRMN$^71vB4^5aPa={ERh<VQ0lgq=oovVZqD=>K+O~Od73$qk5gQc6`3(E-jj{f9Cyx{f>Z$5d@TYs(X$2`>zy7o$PDRUlN419Ys25x7Yf9y+|EKmwt=SPiy|=PkJx;8QZ;Eh7OKsc9s4%Od@5&esUz}SzS;yIyOm}WRne+brvc|FpWi4u3D~!-}P*bg~3#_D!hG3#z=i>zn_r%YvOnZE*IA4tK98`!^XT3|8Do&RBUJl<Akb+#eBB?smwcNTU7F1VHE9gqW@@4!dJ2@Ma>DtYQbKbvsZ9ny%58+f@5PucNQjWXsN?DeA|9g4NI$O0p8U^c<RI6^C2&&?Y3Mpz|m-<-FJ5dTu*e>%rw6q`Bra6gq;YS7f<=S38;B6`=b28nz`Bc6)Y+lr+CZ~^~zj2Nztqw|sz#7r5&Zz`OO}reESXwb4Yp+P}ROaa{RK3%RAM1H!2}-7FCG}qFCD$v;YG00fa&eO@n9SvDQ+~O2^O^i*-{uwm9Qw_g6kTb)b_vkR)0Ry-Yu&edQwy#S;AATlhmcvz9hb#Q6+jfPC{$tj^-0jC;AHmWzc{?fD@>;I7u)jN&6|$rFZ(#JvVvbBP?uxLp8z0gMQT}h<$PDtgH6x6wqAmfAbJ-iUz!^tt5*>A3Rd1O{q6PMo?)_^FO%}Rb<@$D_wBu)N8hEkrb7Hp^P!G&=SJ$f9@-4MRJOkK0DVgJ_s^*E6@0xTl(!RqJG#jY{AnS-O~~t#y^h~|SH9PfOhwvUp0IZ7UbC!9__UyUD))bc$6q1jSCI7;gnW7FF9-IgZU58seVc~wJM(>xzTf)y!zN>SHgL__%X-)6XsxJ2pB#SU^Ddsbp6^z|-qbj6rRgqv(zO3<N6?<ipLICkdgW?L1M1nUT=Z}{YLCxT6|@e=rp7PnzZDW(P(9K^Pq561@&a#Kr@QX*Ks~9R)m3N}uiOJPSJvlo;VJ^J3%@vzn`f&7{v1cWx}8<6x9mQ>SK-JhJ>1u-a#OGF7SY4p)xJTBXyGYpmPe4%<uQ&5BlMl>LsUN05q5pbN`mUM<#VDz4yjUKt=KwoAb((WU@61JUk!e+jzV|xhMB2&M3!qQ4&td7+%$jd?{t+bk53j{zu`vICPH9}U@FKdTQLmgv^UeD)St?9)d}9~a;;l^@)b*d2Cm5tYDy|1Y%+kOPEmyml}vMtyvHz=^%P|;yWVu_1@*%B$^q)R7?D~+S=YufiH$e4HNLbyS+VUZUnLx>(^|0zZ_AQEH*Mw9*8yMSXL?hK+7hzD-)Sk9S*s%-@9;i%(}uklSI3~d{ZWsi*mOb^J^H)P0i0W}s=hNfbxpJbYvbNOOub-OjV2|wdj0hpecAa4d|_(uoTV*QqZGC-t>803LFJ6)9LkM!f!8T&STys>{2dAuhZ>fuXFcet34UI&sV5LiMcAJR;B~8Br*Yo8X>}W*oE*S)*iw^I01C#cjsw`#!r^u?!!4*elc}Ekt~v-nO<7gm9#U3q3w~M1rR8x!PS+Nyywv&Bw_H`&uEq5O3Rw9~;aaV>UfvZz$Ew-|=Muk_=<aPYrmHp|%W3E4wQYaZX|>A%o&(&!U?opL@)eHesB_%FC!DT&x1({{4^WcYxY6qFoK@Lv!RNuH*WT5&tNV4smUFum8I(DPPqCu`5GiSTmK(yyO@Um3V*pTn8O7O_%olGyo4@Sdv_K{7dh18R2+Rr)I;E<Lr#GQ<*Y~LXd0^-3LE&#W>vB43x}v=u?#$b~%P6a6ZYsNqX$h^%oL`AXk`h*UTt4^-;QwXnf3c5~Et#*|Z%1<8wb!yx6D}b7`W%gB?_s;rxv1DcQLpTxr|#oLo#|u+gU_2hXPklyTl*YH<*vPSHAi^`h*;_nmsPpaJDQ!?+wi|_<lBh6Z`u18zV~TbkGohgP3?X?MzR}?hgH^Ahft;N4%AP$B-qgXIek;*M)e@ga|?8~YtbvX;MXcxT$3i(zfvaNM(KI>(6d{cT)=E4XG8MKU7OD1v~Tkw>rp|TF8NNmO>GW-WYfB0W9k+%kNR_%5Eax0?96no4E5dXQ8Ybubjkz`OyesCnH~4+<R(Axwv@kElKH;PC-awG{AGpxNWup<lT}uLR2!n{03nth!>;EELR+EZCV+a9C6vw5BK#xDdIcqK@BQ{~Zx8S`k8cz5x@hx}eDBtKDfQXDp<YJdf(a;U2W|l{ip9c4mIZ;4?3~U&!p1)XtXCBBcGGW1_O|lhw(#3rye`%2xV^XH_4M))z_0QkTiHyzYe8jSS4T{<PxSkb0P!n;`U)?;yziG^`onnt!?=Cl{;zBCbzZ(-@b}Yw5|DLtf;1pMEt6Un?oj!Fv(l701S)iOnJTV>UGMeh^1gaY0OIh5%|7jc=szduSeaDWP!3UDcoj;uPN+`+gBwtz5`iAR(C$}Gz*%s$O4b1`S2eV=_OBkGb{COAS94PWaw}o}t|WD0AKZ!q{7qO>8(P7KjB`<|sMxzDqIs`m!-h(5QpsGN<OY*j>zb6suA|c7*6UZb*9Kh@_Xn<4#}F;>b{SVo7WRRxfdrS~b2B;RuD>br?K0atcBGQUx>B{;Ad%`LYB62Kh<UC2ps4`WS{+bPdO3|#0^RC`1%lC8&@H8N;Ndy~b=J|U236^6f2Kug)yd>5j%fqTs6DsFhLtH%YpfUes7R`2>MmCFlM+-}%Q{hL3~K{}u5GSktoaP5S=&~2MQDJ)B?{88kn`6+lr=aYH)F5Vd~eqP^4Q~IRa}TcJG^|rq}OQP>T8x|!#3M@9GY|7s;@&g@6&5dKeF=m$@kUw!fx>vH!Q_bq289t+^HB}=ZJYz(WyhW+HNsz;tsIydJPbjmBX-66*dTHZo7M_0Jc$+t4*ySC{^|PymGgd_dblpQkPE!Tk&Om(*8?{tCAuHsF!DjMXuDaZbc9h@B8#Rg758`R#rYT7vO;DtdB@rrwsF>vQxJDTH!%2HS0^)7^Z&>x|W3$=vN-Q-gOT(oEeWY=e(r4Zk;fY8ZGhx0E0rWKL9)rY}LtKRf8@Rz%~7g3R6P;JVoG$k?z9w0k6Hx#ruZ6Pvf+2^Wq*S5xo<XVI)4_-wO5J(;qliENh?<EOifDz6@st2+HgOFI+!}(W=MTRfRML6zN6Ab!W@vipoH9!6{C4HK*n&FI*=3sO?#MU}d);vGzDQ<=Y%iCS<yA)5-j0_vRJ4C|#visSDzwj8X@Z;os_2tM1pCQg1$6x^LS8afL)t4_EIz=?_lNk@&5S`j)CK92PXn%1+gRWLos_MY}2SKWh*vgRMSU`^iMk_T-nFHy_V=3+EM9B%m8pmtzYgQsMKi2bbrB{Q>GyHmfX+qXR)^)mJ)7wNGyQqv>1rr#`qoU-RJ%*4)#2XfInty@6|gurJ>ZZSnz=!JG`s`|i!B^SyWT!Zw{ZDX!iU28K3*rNMDP1HykUyCAX7$O9^?K9wyFw4^+Y$Wgq}a3!!{j|*U|Vr$JO*;J@EFONO>xXB^RhI2A5zudp+eEza`^9t2#>)keRuSfZM&-=cy7omZH=l0Zg?lmpB&NCrcl*_HVeu|9%5X%36aSiE%IVzbP`Q-Ix@9>KS{l&=qb`7U9`rAg%%gkk~%UEF`1SO_Amca_<Q!h-bLXfRXr$jHL+Ap9ctg%t?{4@A^$0~2X{`P)v_b{8!mvxzM-urA$8~0vNdBMuvcV1*eOH2z<iEG85sTa5IGDDrcp_%b#K=}&3-f_y?o4?)N+a0`(<+mAmU$fT<oHpjqRisw}Bw1fk-Y}lzv#`s<N7CT0;P@+u{0g?d;*l?J{q4%W4gHq^{5B8Y7w7vleZTte=S{ZK$t^g!W%x(7@}moO#Wuir$xkZ#lkjX3Gxw)niB^w@(c@J%R;O;?<xKU41cN;|QTbD?c}<h~A;UmCLQio~#yBb}Q52~3x#2weyhb7+09nEWp%K>g-4X)V=AegNp-Unc?kGXfEcL~p#EL6gPrJZWYT3iYt5}qOsKcH3Z(dG!I96@a$9wsK+C%X=IY@B#I_<SJ_4XddbKtjR@^$VNB9WLYe5gxT7uTB(-5Zr>Wb0*6H4n=|+_@?hUByS0msKq~mA9@yk=q`^#N|Hk<)onPpFHO!sjiL3B!Z}Au477?>s@wFu5>!A73mDZ&G#lvtNIDthv(Kr-9WR|Tild%ESZQ$cTVRr{72=hHQe4<I_+7y59$Veg!8vfOodExiJ*P!y<S3$J5m<FT{qDJ5%>z+xLhMPWk@7bil=2rI_%l@0Uw=^N%&hjj0;1)r(`k&hTdmy+N{^Qj$t757dKVf1v2Q|_0YXMAT7!(@;fK;0+#{b51&C5dL3)6Rn<A_k$73f<qlN67|qpIYlpblVkSUjyHah)5lH?}8=C@i`1`Ap*r-sRdmpTly^dooHCI$VGGJ`et$H8BY15{~)lbWF-%OG6d5;gn=~LR0<VnIAB^Znq)bxRRZvK@5eZ6*DkHraAhK+Ysv>_|p5uMN(ACPCoQ!GstCdPc>k`tp@!82Oi7>*U5JzMzO>1>I{K0t|=$#`F}=|IjKH?OTuq#gw67y>ZZBlYgt#9ltU4uzD6H&XCD6y3P+2j$_`dOo)F!4=2$QIWk=Aw`Fq6zg#=K^NfYaDP|Kp@f{E_{yQ>5z@I+`XtKp455_CBu*yeb>XH{IqloLG!c!(gt(nZvIPvnRP+H+qc-ydSlwz7T5C`cD?mcvy%h#98O(C6!oJnfQtm3xGWt2n`Kwan!gp`B@QE(c%f!zn@i!AP-L&a6&igg3ik4BGgLXm*F~%z~p;LesK&U^(>y<S5!GZQl-e=tsfbtUcN2fMLMPaZO!QHpbz24AUD&r8mz1`Mi<liRoZ8+X{>vi_t8}wQVK88Y-Q`xT%w5h&r)h)}(Qp0jWgbDi%lF~-F0q;-CKs9zJjw9RI)2R^BS7>)KEGh-Vk-k0h<i93sKN-c}499f0<}*0$*Sy3Z)j8TvBF&+zg}zn)s)dgj5|fP2zdZm+5`Ff%gZmcD^9JVWt?vi%jUj0Eia90^J^8cQ?9Zn07vnKqv-wE=vWdSeu~Io<k+{4rofx8tBJ0QX{{eVJ;61HV@T1;=pYKQnu4Ta(rti4w9fQ0b_S>ty?f%;=zU;@>J^STQzIJR{O?|~pSW7(za8yAMW`f!o+XqVKrrd!@Csg`Jp!gL}y(5pedwx5xw|)OMg@2li*UfsLy7z{>7cl7XE253u0j`hGT6|$;cV|?$J`wL9QQ=qU^c7ru`Q9(T^oIri)6jhzgRg7yeSE%O_V;6sb_qR?O0ci6nxX*Kbdty*l?w|*pz?p_9)0UtQ%TsBp{$7?Ie^+KS*+DIP2(lyh)y5pT+<-I22-xvlg@VCbfx>UIG8_SC)t>hy4FRO!O7&}56A5~ackTj$Z!G_1m2Qv)h9^|(}4O>IMxv^bGLM=1ESFIO5Tf5+^9Q%V)l$ym@`pVpzPZ2{0~OcaY^Rt-HlT3>N-Qs?wE%v0w+TQCF>$L&w140r~o0HdacH-UUF?TO7B853ImQKZE6v<eNP)}TelCBl+ILeerFWND3es&z-&ijtd7OXtWrr>l#LI%d!rcn-kE7pVg7#n6+f{M#M`giN@BMUDQ>;2`w47tKn58%g=|_ny64J5xewPd2%%>RA_#XtBMH&i0rDcG>Ov9q&l_Ed1Lxzh+|`K|3!MPXN1cN0iSFWnV8YH;4pGTPgL>2UMf*%1`8spcX1&)%Cy|Tm8Vegek;WUW>Q9IU@t=n}(gvBGPQyc`QTbi7u@eoWFCZ+06i)XSNo*sUctL=s{9g{~Nr<a78|tP#5bHMS!BWf6psTnffPcyPsU52At>#x3QM6JIdZeoHzE1B`_};N;VZbW&X386uA3Bm8?*Ks|UerR4D4T8=#|KhknT~}GfPAReh>_KU^ADeJ4RN7Tn-hYlw%09Kor_J)FM3i9CQ=)7i)06S=9NY#wusux6>KU26qMewGeec|+fux**K`u+9h+AMxS~F1{eTN0shm6}+gDajg`C6FXds(IK6BAg1)OO-DYKI#PGKK>;2b4Z<*B=ZqYi3x<I<H?g1;dSbEi&$N^k^s1TMS5QS=UHHLmNoDV*%beAA{AIc?l8%lpBxtRG|0ii<0C!?AnByPz8glDKu{Nz-D1?-SS7y@_+ZT+^XcgvfM?7gT~Bq+8m5gA{M$nhOxvrZYPxK1B%Fw}2sDwtlvczgUv#&P_*i-oAN#4WO&xtlTY$!Kvnom<|QDD}0=xTOqhMy=KV1+Mj)O=2x<$3&>3UajV1_%)#;jG_aR~1pywqD2=UADSf%Jx9xwM$jO#WSMGf(r%jtz<?|3%1uPm1fiMPPPnfmh9|<fA;jmyb)c+olyc*hKhptpzs7;v>_et@+3p%zTe1!9J<S@TH_2k-S7x1=~vq_n+-Fz<Rjr(PVm9pp}tG?D9y@PD26Qk~|Ps1%lAsHE8A5xMRjJQN+RlB={Pc$y&@T1)PibZDMJvq7A8_ZVo7sK+))te6IFMBwz@W?wOjqEGQf?y_V%TfV)j$n^kR1$hLy%wGLgH5Slw&t&R>lK^4UHIG6z5T&tFW=^5zHskD`QEbka@3+wezsud)c>Qhh4|nO;hxrYgr?X=_vb5wd<9$YkmT*T-~R1w|6kVeWj$W^>wWm%8}nX=q$GU!GNfQ;_dk|a*FHGezX!yBhK*l=)pzjm?V!Ki*SB&1GJW5s;p^6X9jEVi|NXe1<m3r==0Khs-H|e&4{}Mk`8(=jT`j;mT%w`AbhwQ;)Pe3D%SBN}Z?p_BeWEQ*_u7~%{jV}vlBKmpHe9DCfd3U9<%DO!)r6)!pZF92=}mKXT|=P?S*24Blm|!7nNG_Ia>w%DV2Mpu#djm3NSyHpYa4bVvr+t>7INg^){}MpGU1S`!s&&mhDTrCrS6L$mpx20sykO#0q^u8EL3;rf@Z%6jfZ5uB3Z3_WC3;Lh)a;!p_v{&B9yD{=0<m*oF1H2eTk?m02pV!r<KuCR>zst7DfInSE4gqM^olsUq)8*9>o6lzD(;OtbO@+N;(y-L|lsne9{NJLpO~D<pXdKw?X*Ch|*Wob73@8EcY}Mdr<GUdbQRxI0dDgq5WY6Lgv5NF)d*S8am!~ZT7*;(TTX3?p-$r^8Kj$HJHL&6*sgHQKYDn()sJa&D%7s3R#XaCDO1UHLTULg2EM2oj|l#5Wu@H+^8490k^V)lqn&ELz_D2-<^R3QYRkV>FdBb-=pZuV6H-rU0tPLspAtFkx#(e(3T+_AMcPVU&^ty>2UEn#cqJOhLq?%#uB`))cY7tn>MX(<E0^m#0tl`hp0mx0WntpNMUQmG_Fsq?Yu{8s$2_e5tMd|=Lal+)K{U>&xU5*BYLvuxOqv;63~q<Kg@eAS22s$$hD3728*RJ4{2(-D8ThspZ@t|GTzs0I+OG6&FeE7gps^g2j$MA)_>endvd&#A&(BH46!dySQEzJRTEDERxUF^jIx{qd|a83JAeyPBH%%{IvsczkGuAC>W*s=L&A%p9*L$;Brg@!C$3{Qif=<Q-MaaB&Ko$due@BUeGxvXgIv3lHapwY0@~h!hN_Lp%LGPN()ZpP0_yI9!Hd?*ZV}js)EU=D!IqkY;8nm;XQ!gm(Flp&Z`4=c)_yXOlQsG6+RaCE-nnUI2d@U}SP$AmyxGs}kW}`L`tAt@ULHfRH`FKqRqAz&WCKo$maF{Amvk&fPj8pwa^T-HRUiTE+mpR)|70iM)?~VG@6$N#)-P+q8mj>AKu87OAX|2YC@f<W>?_}p9v9e_+pqH$?4F*(CfLGNBHX)$Z;Zu2$=tI=6|o&d`TXsu->&T!H!xYt*`Ul9Za$H}Y}{{ayd&e+kZZ0;uYe5H8?57qw!RO#T~Kv5xmUqPMD8@;^t~2RM7Zl?9?dHbdAsh}$4#zawwAwGlV9%JbS!__z+YCEnIvUKX}lrD4~ho$dDx!5N*Zh3^jm4YR<!ZZ=pBTiuQ2N!m%QEg+sD0~z+@p`7G%0+^KqQEYFbOZR+?T^Y)_gC?8XBMYX;4b<3bEkEIA{y`)Ba@XQcHNjJ)0T+n-Iw{>vDCn~T?#dY!iK&3He2*d#YX5>RLM_pkM!kPo$-5di-qRQw~9`i?Wc-SD@E`nv`Hhk5(H{r|WZe;k?bxBLBUANj342=j*w^vFL#j;g)$fCntzBM6A->>bTnx$Al)G^ps$fiANlC04)<{4c8FluCn6^(jJyEfa&5A5|+DICpdi9c$2-@X}7JyfONfJUu5k%@cWh(1fG%H$)ieTKxjPeJG6lZTcJW$18tlTE}w@u;cghvyGd%I}m88K~am>6sJoxMjPSw8<Nw^w0KS&B2|VfvyU!v@%4x(Yjl$9NsgiDT&H34!k*mnGCp<p;_>yUZxw--zwrHal+UOZT#ze|4Ei3eNAYJJP33=uq~rh(PRQCL29L6Yb(Mbn_L-&h=a$S%B1)Ia<Rftf(}P_FVuA`-NXj-Ty75f79nUtv=+PFZ#j$5z#C}A29E!I^w_+FYXRO1KrYgJ$IbPEBsrJyRKQjo38jg#1Lx}>kIr;1&K5gvau5+Kw+ShQRt~wRvZNj0Oj@fIM-b?yHXqSkgH(sI!!21<-7Z}9l1%{}@hy{#%L+in%48EraF2xc=NRo`>mg#m;06eJBJG{UZ9Ya-2rA$|8ef<$sNH<U^cd)MAhSI0faSkPp3Yz#_3TX=kq^Ka4A02aAzAw=G{Jl48TG&s+mpVKJH+=@Fn7vR|=#KtEq`kfmiIk;dV1xRtYvb&a<dd`9iDwD6MJ6z^IJc&(*x(vcNCyK6DZW#Q2^5SqWsZ_W_83$-4=7D&+KT)~Fdmb2cwes9Nt`xqUYdeRy#e5q3dJ4Q3VEHr9(8PD9(95Nfe3j)s}IACZDh<u1T=eefW1If9yprujv~~OVKF+}Jp|0t45-234H}$$%@*(eM5%<Ofm;bT=w<xg#^Zg{rZf4=#?7nCz%RrDhLX}!og&O$tlPEXnzFcz0GN}ErG8cCR6`%4sp&Gd<SGhax>YEs>}D#2aT_E)qhv?)$T>Ds;m!<$V8aG8=w;X^(>NQF`O3}ba^Adob(x4EE3b%6GJ7s96HcN85h_1gDd_-=O{|5?fqBGGM|`B5KhWoatDqfZT1zLCp?6bDxXoXQzN*mW%WX|Ye=?D?Et&4ybS9@gn-;Z6W*9?OCV(_*l<?P&zdRt2$&+YA_#+^=9uQZBcqd>uHazuo=PFvB=)?)e%G$P!9LUtHmtUTo+T;QzQ#qTHU+&y|Du3Cxd4*v88wKhejpRyGcy|tURsg5YzeJ^CJUG+CU^whNsvm0<tkd$iO(5B#uPg?C#UGRJo;=;;5hkPgi(UEc>P@Hfw{84ok>?ocC2u7fMcnEf@W%+<glAGojrQ>x;elg00~b3pJta}p-=nN|X!7>sZ+G{02$R8l*^}wU%?ESZvuQbSoGPrXC;FDbnTwF>y-`t4vod`E6C;!Sd+hj%wcc^b+kL+s+}i_u+sBvrc-^u0*?VouYYoXh>RdTBU=ZBN-<Q<~m;Dn5e?^R6q19LT@#USreAhn=`#((Hw@G;2l<yPt{l32+a||p=BOm4K`b@OkX>M;3T&VNCJc`S8zK#&m02-<Dm<>rTgx`e46EF#I@Ac`?Rz2I8b5kFE`oR7qkHf0ds=IS;wkYuty1KMvb`UiarNmJ>xuz82F!0DUETNkEsi#ZRGKZ8@Qj{FmdrU>dXu<>}{3w|!4_}8~DfxRL8FbJh(q<H=IaLqhe=~HCaz1(BE1DK0(cv%a4>ijvKdwvxTHYD#`DJzwsUK{`+QBor4|;T)3lpRwtc4z49l}uLpeyR#QLigoW1L!foTGVrDkZ2bk*f!WHFoExJ*oIs6l3Tw^qs!HerWJn-}~}f&kx}bTv@TpAX_0u8#M+YB8o>e)b=BEvDE9NgH5ImnP3T`%Un15FZDH$*(6hr<^dx~*i1xIwv945{RZ!f%%i^3nuLE1(@-UskT;<tb38AK_0Ka(n|nmwC}Uuwkz#jk6S96EwbvHCSM)<U3G1gfvrD%0&LEXSGEfyaqe=n7$%I$iKMuyMpFSEu%tu5@z?k=;)gpqziaU=X<AH<u=*2cwT&32sUxc^qPr8&k*O05DUKUwMUgUlPe%8uw;0^nz6MtW!_sM&2)U>Lfog}>qsSfiKCx>iS<^i|+)+#-zKl2Tbp}N<=h)2ME4XvWg-klcvL*NICbc-65fn*>i8!${b?B;6F7QfB*MHqX85Rf7jY7E_8lM>2!hGYn-k-2GgozIbTeH)1P#d@E^_nysbGjs^=>%js$pV4BvL;W8J9by&Y{s*Ok+ZXJJm7gtDt6MoS+qjy4*9~hsMxU&^UylRkZE393ml_6K_v*;220Nm_2?f4^IJ5|0)dvkA%gg+|?Z$M?rZf4=*3IiHH+G@7GKLNRu{=0<knV4JoEG)yh#u%bNDJuGoWbwkYE&OW=>=!6WY+?3j?8h8_e8ArG3$HGSO6^mFF9%L)*Ts;(YI}XTgBOk{Bq;wlR0nSygu~x4H16B7>@R&is_l(i;|PdouO-VfzFl!T>#03EEo|+p9g9|O%k2Hp(0f%z*<?CA}|wXNfL>kVccKdYqI*2k(}(w`_|0|^SyENx&}+YF{F*#5@yEr?P-_vF-8vzUqBgKtDqkCdS-WD8QOUoG-mplnF9wl#}b(9sTEs6vY7nko+qz1If2<;PG;qot2ZCcU-oWZ;t#vQ5;p>~dzA0!yBrw^a)tWP#wcvFIspT?60Nf2^Ec$YL*EU7%H+@7;&%-4cHNVwo1MZhw(}SJ^4k@hj_7Y2Ij>SzF$ujCwrLXD>`h)mkaZQEna-)(hH(4@-3!)ttA{C~e8*bv_~h-)-)`^i8YbKMvMtlin-1r+anp*ly$`*W2$4nq$WY}BSm!Ku5ILYG8R7@!{*U<a6>+`8leZs#`?|L?cp1xYL-M+4?<4ryneSB${yOdZW3WVN{TfK5v{f7OnR)sNg})-luNdnq68Un~Uykg{&VO0JZ~O3lalTK}_nZHI+yT(4kJUh^tJFtcQvbM;?AW73m5QJ2Wy?%Rbh@9Ae+djfG|tUqzDBW<7{Fpc#G~JGjVjy#^$r?!Fr`Rc&6s<Vbu_qXZjjVAM2Fa+c9hE#x1{FLDUj&9XJkgSB5r|O+zmncOu|+SCmwi1ag-OhhSZkA=|_z4dmWmFErnTnn(}UA6v5XYxCOJ?^%vVQa9!6TM}6WzVP7<RVOHz?s$gbd+nC*VVTz?tt?Gm1koj+)Apwz{MKQK#%O1o(u{(j-5IF+$B$#JR?m%IHd#V~|keZr{`pco|x9Ia3FH&x9NWy<_&b+2E`Cw&X^jd>2*2Q)XpUm9V+9jHQ(|mu1=CqS{yR)L;r6F)NMFEy6k6n@EnEUF2^z*}6AW~Pq>>QN=iwM+h<Zc~+<p#9aGNL*VgNQ4T&=+$>9hmw|gZiggT|Vugbmx^u(&csTUYj*9s{=R6YiL*G2j~<U#{C(56}<0$!Du4_*9A!jy#??ZX`Zrr@vAP)y(Q@7?}#X(lx94!0E8Aiu-uw5J4Kb+A8k<GX%!?b<ERQe8I4!Jilx1?R7ZV_B1oVVjOFV>y-wk@Thp>KS{Yd_Lif7MPdX6fZ&a!(DK}76tWVJ-DmFyQS|rP<=%yjf-#?_IO@gtiBu=g-aoNyLNu%4L?GCusz#o&4adQW_ZH<^>`C?V`B|c1b^?p8i=bx5hzFzNBIPKT8uuN3sRlM+RsE{|ot9{jUsR$Ow5?XP;DPY30um&QYbxgiBE}lRUU1=ho0abMK{OXgGv`M$qjl2vEF;-ne%W6dsq)jW2h_-sJyf`h<&9@<(t;cl9=HvL@w_lc*3Y<CdEz&;9YB#hH>YVr%B1Y}Y&}a_)vE3ob(vZ9jYaCO?OgcnjNc&<C)x};Aaug(2bovVa%9}=UC&Jq#wYr6;d+=@Pe=&};5t%OBbTa4do7Z=lD|$zb<w$*cmp9OZHVnh4E>Ncm=)zgKpQN0Tl+Li9G@6$%>y3mtp}<Cs&Ag8Q$8W=`kLcpn;mickmmix9|I0j1mSnne?_)Xb+Po~Rp*s01?1b5Q8HE1OX*$zlyF%j05N$fMm<kG<u2#m!KgOEKqn9hH(@4wFJlFz-@`BfRoykkT+}dRPf3=fui!$H4`C!gF_sa@@!p7PJynCi!*ZWtHe^!mS@OIby5-NTKymF&W?1ZbzkPUdxH8lbquE<TiB9X~;Pabae1+&%s#kBl#`KIIf%O=iCG@K7omA1egMKIb;&ER>V={|<M<1j~E`;=N9f%osu@%q;+us;H>cX;x4;%{g7b_$c(d|Q?2-o20Jyl?L{5l=|P^4!vS(=Fb$Z!TE3p0Jn)rg#^={+~hQE8cnsC2!~bc5-hw@G_DwBl3OAUgz(<GvA9yb`o3^sS7^Bx{zy$_KhLEe~*X1!p5(_>MQ#Aa?xKN?AyG5S-)@V@O^E*Pt*5{|9;$0c9M~wWWY^N{LjnZ{>#7pw}1N||Nggs`sd2s>L35*fBrxJ%YXZy|Ihg6rS|S`|Knf&@6S*4ywtBkKQj<vIjJu?Rc34s@?F4YC$)omft!GFL%81}z`8{_1SI&3i&lkbq@L=-B4X4s=t(cqWa@zb2t6a{BN0`wX0|5i;Qj%(D_QwS<#M;Sem}ZxVgdB1L+gz`@|}Uu&;cgAUl?!oJxd>i*=A(rr;78K=d&Xct>Qm%gf6{-OVJkGvqcwQlE(pryikuhP&OxDf)UkahZ}JM@WMKvwD*;TT{?;h1o4KNXPwYYz}Y{V@~J%5HIZi2VP5Ju?=o2>qiD)TEq05p=B}QO@Ttr}S}qd8Sd~s)gXpjs2JB`=Y;E2W#&=3AD2I0>%Z+oe<PfEdt&6B;Jy6pQ%;X^O&7oc+5P)AGUqfQMVv5hnz8Ff2H(h;HvM+K#b&Ht*6e?Osbu2Q^nrhNXpm5y>gLa40!ovz_q&!lZf)pC`hf`<sVin%FqtQT3YnSG6WQum;gUSFV3`z*fDVRk83%d;gh7LxuA|=)_2{Bsr_S_OGlzq6MVaiw}G7~oMnRj&(0ipVGsqzB4rb~7ov8hiiF$?NfQ}5m*?sEsbf18IIO_Vhn-+>}8EwirST8=2H(fGvD#0v%8i_O(CA0UgC)ji?ZHFLPg&O8*Kxh+cK#Db}SkT&vm%qj8mB8!4qL&U;8sCTaCcj%~>8P6Q3cvKWC{NQp&Dl@*mdyFL^26<jvpA;gIBw4;Ec%>84Oym#+nrGm-x~T&6dY??gyD0f(<`b&V6K(GbB=yH15;g(*q#tGggSlN~9g)1nJAF~BhMo;}JxD!p+gtgy^~`S;=aA}9PKIWCI(?ofMAOvgWAXHE{R|nMDF>;`+As%Z%Nc~bVtF%*bW20vQJ%aqUtV&tW~;X79+-i5Wt4H|ieuFpj?tpd9@Avtotci5la@@kQkBchVo8IYX#gKR68NNIOuDjWbJ+!ihzJK=89rCQa~YR-3eeIzIQC33F>)@hH5El2s528B0!$7_I7*dD!70+#YhKHjw7@XLb>pAmEXp{n*|=@FQxvo1&lX3lEVd#!uSv*+9`(Z~Q;Ovy#!mq7yJj#Ka?guGScWyz2##dSk#AE@*)qjAOb{p*ACLu>4KVaD6$)W%X6b>xf%wQ%?@^#Uq~sgFRNGeXEtANa;SUut(V(ipP10&|%LDCk?NK5;@@6|$d0lfoYgsYJ@$@lf5`!ZWeRYZ!I-#bJaSVhYa#-A-_--(N(qD<uy{IEGreV+5XYRAHkF`TlnaMwE5tAYiWqWhk_w|Zu%|gi?3MQjA98T=2j1V2;X?NfFi2uTp<tiXRZ|vs<x`Hg%y1UZBHo!?iRn>KS7IL7$0aCMLi^cpWq<{K&hW_264O}Oa&vZHWWRqK9^O?n~21x5xeVOv-Gr)kRVwjo$0(6g(VPj@RO>TJ1l{NrQ&|?^4Sm`PGHiadal~a$DH7197plBc_5W)a^U&uq4>!LWUAi;=Urc`#rb;CdgZCCOr8{uMR5=^E#K0}eUQm9R6oF+i}&H`O=ATtvV3?<Wx>_86(T835kp2=<?=lW!gh3bThO~AwGxUy$qk&HVBp(}WcJhbDY96_)bN)sq93WH->+2!Z!8RXE8Bjh*|OQNPMpuj_Z#^9zs6UWSNN&kG&ntq%zlg-uc1RA%J&WA-8Do<Th*c%3xHh{ujrX51agVhL&jzDNd5@qTHt>)C1qv<3J#g-Z>P<1d32o)iu1|fvUt%tbi49A<NivNQqr(M#Sk8=T?x}RY6_K0=ZMsz8;$C$@3F2g<)j36}iMBLQ{eCyl?ttFGc>v=P^P^@d1nUMkJlv9fzbJsF}gHSD$XT}Jm$3~JWGpxxxapib15fMGsNaMk!VACuq_a|9tib`gq=w4^|o2y%ywZTg3@MS;vJhr;a*T@}E$Lt~`BQb0Fq{qyZIm9|YNz&??>DRO|lTZBiL?t2fgN=4LC>@(D0!?UiJ!R--kjx>G-HfQO=Uxmi^`j1bvZRJxY3qePPkR^A0^H_)LhUDSbvuc>*f6~DuJKm^m}$hJW8Nm1f{+G9N5Yxn1R1#Spl-t#AD~VJM*=H$R_Ihg;g-z2uE`KWF_x0@R6XlJ|CV=*z*wp-;T0nO=^-B5kj_5y-G?USI$B#s(+h|t<WJ%s-8ouhoA@Pzh0$)K@gSf9b2rsYiecv0!d43ewBqV5E?{>%jj>LJZ79A$-JU%<G+}KT&46h1m~CkQT;f;K5Aqrrdea)A>l-#?YZ=Vpbeh%VO%c-LO)|_iLu2HAaY90%D1K05Jli;y&5?9)aI1(^F~}PkoNF^N;7Ai1;Nr=IJ(H-!c%&uP$TeqnZa2av+$@Ug{<BarlYfv_#nF9m;eJ#|aFEu-lUYUY$uO=Xs<e=p=2+^JmcM2OT|*gpSqno8@JFb_M#E@%m|jzTPkW`C)Psv*t$ZOl!f5{kx`iWcECMT0Csw#(8VI$~8%jUrX+T*+56Caby)s|bZAWVA8Aj`ZsB0!(Cp~-UeMb`Rir~1Ddm<wf!?348m7s%3OZGiTjUX<~D<$swk(D_%fZ>d?b$P-jgVe9^E<(tAZY4m-nG8=ol@H&HfOv3E?sUXMf7w^MKdCHbRLPng9rPr`PI80fHO&)><e{}WFB0bH@ntSBEWtAXKD&`dPi7}9Xt!94;zAIq1_T=HrX1qRsEJHR(<s=IP4FkTtR3VdU?0VwGe_|<u(s2%uVCoD6W-KSp*&=!F6ZqtM@*?^3qt_?lwB}r_ECgIy-?f3j|NayXbRc+5Q7LWu3YXjMS_o1_L&qP`gUkp8kx)d7>K6fOydO0N25YnuXaS|uBVQcNyhaLXNqe(bRCSexx$UGR_47J!hNlo^ql$~Qyc~y6)uy+Fcf4m^)@nMXh^A$7&V^EMSq;_3gb7vyh#@Mtt74?_T{0<8y>P5vo&qaYD741jaw(MSINsDC>-21q`Na6OSs`ZLklyi@{rHE|7&hg3beihO-9M!484IGRGCubQZh&tGh?}$&Uz#U?g^9b@C#C&znPnjLKLfP-f`PAOF$Z3AvqDID;&dwoe6c4Yg~H@d3U@=h9Pg*gT`P<w?$^ln8gblrn-e(%7-y>J!$71MWP77r>yH?Nq#Bi?<2;I{^S{*FbYX9G#t-1IIuc7w%jP-xZf5*?j;_l!xvo{f*ULdWY2nr&TW?cJw}=<IZFssG1f6eEyMm02}}TAk5S(3i6%_1i5=BkuupV7GEJM_sAJ82?x_xt#Lt&@NM(`LN_tr1O$k#t9Q^C;p8@;B%c5xtlT+s~W=wr3DmViE)PdK*!68U=ghp%yWo2|XkBnDeg1{0y2ppG8*1&zT3;;uO9LSAsSbwMLiTd3cb6e45K>ZpfVbIAk>asqOcaEg~Zj6zz^xlW!{0_*%<L?T9R6Y*EMkC2PQt@$Y2HT&-LNI;IGhidVFdD83bB3VPhtK!{tkUy{O#Ja-9F)Hz0lWHd>f&PvFcc~&Q3F#Vm=}E}sy`|?i*(s(!49m&)yq<H%KKrd7VQyJ%};YgcBZn<l|Yr+Tr@eDHYJ*!<df1vMYd;<oV&;58x7+0+tFd$LvDWJyVoamIU0@7m38nH6J^QA9o@D>O42m}tIL=elk&u+H&?%y+0fDN?HYl|<rnRc#yv@iDEs2t5DkphjJs=(jbGo>8ave<h@{d>G*BX;pL&u9Z-=gfI(1)jrVn?&i~%$i_TBIa&qpYszAh5xO@3|Q=)tFSY=MX_rvGvbE_>gue-s`z#>C7)g@>+o=^9f0TBt^oS%_q#<O!4}nUYj{iL!jdBP#cpSqN&gX3(C|<E<xk-}D_4dr2J_1exlF2My97fHFZ>ahbegxxUR{kxLW6l<p&=NDkfqmRU^F2T_;{2FZm51H`MJ(S#|-LZbMBJKOi<-X^C;max8l+eedfB_u$XGUYuJ9|SdNdf^eMmAUdO9y%<bV5nSdU~fE9j?FX1<wmE1-OC*91hGk#u7qozn@6Rt_(7T)MiQC0Ju?+Ug++>5!L!^7q8%B#6pmo~(>mN4plI@Gl)VlKR5>3xL6`BG%#Oomsyvd6DJQ{&0lsP~CqP{Xwf0kXXrmTHLXHIm<Wl_Z>dI1)I}GgdQM|a`po)E%pX&d}eaw{hQV-H$kSIw88sf?KAE_AbJJ*LvCcI4vQQK|JzBOS2Js!Ddbb4^n$`)Jr6aEnvjOH=SU&davpek<CTxc?kVZS04b|4m|b-e0Z*zoM$rXbiL3r>TcLe>$rWuRTERGVVFM8RPml^eXBgL9GY9zrdG4oH9kxw<pWY*%xEE}@92k9Et|7#a62zbc%`l-xyatw&tz3AVw4O?yt*{18Leca_mm(@alH;-Nu^t>(ydnC^oksN4xht6@J8jDT2yCc0hrQ=%BER6VocMz|FLYehpPo-_I`9RH=LVJ@|Efi|U-A?qX3<^>9SylX|)y{F!FohjTafNBn$X-wGXt7kZl;jn0oGSe;NLGJ|?P$d-5DcYoX7dMJvdD7$?;yBm`id1qH=h390O%d7%9YtnUlTon=X8KNJBt^R&aE4fIRM^a{HT4PTJ8PHP6RB3IjI{U-<Jt+XAA1lw$^0vUcgXfs7Nv6nc_TzSBAjqThs1^VOsb%0dqJk2^2q^C-7*(I3>GE2o&lq9y>c`o5CXosR8+(tLjz3l(4Z!AoMTq1fk3)F53PL1P)-lKNjC2>>y+ahrH*5bJf3;A89Br(9?`^#;J+fiL>el#B@oB<y)+cYFb>z;^fW*Fqx!&XucMw!zfajST9cqJUCxGcvB)?ouonCRf)bd-@9(}{Om<*ls`u4K#YV^>>&;yT>fI?S6B$;fjl=&ypT(r<EhAt3>;yDTI$u*`4ft1e-UTKXu}Hn?tq@$qU?u4)*s4u7LgZ0>*pp&Hd>?mu9daj_9ydz$VGYnMWf*GpbT4)Dg}il2g0N2t?lTt|YU=#^HsHrN8F~hkBah66#4ft17{bF!MpN%WVL?^8mMf}Oob{pVl;VQ`Hv`<1a?VkuSClp4JjDmQcuQ%YA-7`4kG<3yTb@{Ft)$c*IJLC7<o!V;4+!b;i3hYbZUgh4(U_>uOE?Td?MkKeV7#0QH6n;-!1V<^X(rSmh_vRZB~57+ibIr5JD#%=!<imvC*@?(LciO!ex4wbmYOG@Cy1&gsN81I@QC{n@yZ<K0s0zcq4DcO^s7aYS80R1ZOXe2;0K6l(6VWdfnWnMDY_yd)OnHeZDGA_tkJQ_L#`1HlbuPOu>1)Gz5MZvqA^NYqotIguZIbV3e*`)uG(TG&Hm}HP=uC<qhM@7Hi$3D`{Zt|uo(2g|Ed-lawm_Ws~~I@(CbTSm)Y=5|MpZfQNN4f4&`=i=$XFQnt85XmaeFJK}%Fs0Wr3-chl69IWKJ^3Ohn{-a}}zfhK(#is)oFkOY~cGz7bL?Wg{bsO<Aq7j;<ZpYusPhcEkNL|u!T?nc#2uC=FE0wtCfS}I^Bs8htC4-qNU^yV@PTT4<om*!OzM^B<U20yC=rU<G2nr3F1encr4jDDrYrI1z^f%s_Dw=yRD=lXn5S4kTJ>=`{%`J76q`GRGd0n~_ArTE~EX(y${o0pZbd`_z%uR>*2RmP~oiZFQ^JQM(%@z<$~v@tVK{1cE^1y4Z)Ua1_gx-h|f{E)+3N1C)LHAc(@q-fLzA4A4}VmX38J;%f=t@%tjx)GfMI#N#CR3Gx8mDpFfE<l6(sW0tBR5#bn4A9y~*j4D773^4=B*3%ydkB4Mrs}|fXE~A}Q|b#!0O1-OX;x}J+_dw}(2mieQ&_Qpe7c7josLNl#|;o5<BiWdgoB9ndaYp}6LloZyTC^w{h&XGAnKR-)Po$_o_R_86-U1y-()N}u`rYKQhY0C^CY(Q+Ohrh#w(y-G6|1{ScGzq#F2h=4TWWkAwtwRBX2zbRfiYNIH={au07CKBRDc(m{}l)vBftpV}7N#eQX2ow}vzk0ALCV+7rACsHlNedTyClEY$yj9~jen&tQ3Vu~%)6a3~g_a?vK5OeYBrFlFcm<*gR^M+J3Z-;!FBLemb5fI78DX02RZkHliS=X@ua899Fxej4BdIT8#Om`zJ5WJ`5NcTTx71&DwlfCF78kO5~`)mnh0LwuUGyT>oeFJXgYZx+GX25JO+;;qU$p7^zqW`yZ?s^LLhx9IBhEqIJRxS8BZG+no7S5O9rr%GFVU6SppMrc^L-Gmm`7)tHW@OsurBt`<|ig`FpWI3b9<q<QMGf`v^0hGf)VOaN!Tg>-02`%L>PC~`CjQ61wD>fh*05qiIwSWf!1qxYf-C~8>Mc_#QQbqkbG!!t~9r|F4d8qed*20nYPvB8&W=-AWDFcsUfiD{!^;E(eDZ_;Yon{1}9x9O`d5U6&rq&0@j;JEsnTfEa_s#vbBT<wtZHgw2pnet+2}eiLrD<ynWfH!wgKJRLaCqV?@%>-%LzxO}R7E~{IInvFyk38og3@?Ngc4a_rLo2-r)%dzBrd+TG!H`K%kzpwc_F%U>nC&=xULa8JQC_NBZFKf35e7Od}<%<(U5L$9j-OeAS!~&KUc3OHzv5qu*aLEQdnnF-y&r7Et2D8uJ(}&1N6I7s>?yR>rCpbDT)UnaA?x1nP9Kz_o#<n=6{a*<er|rC=iQNwFF)C(GiJCcV~ogzcOclVWqZ?Vb;oa>f3CT+aa5UvwQkzfEb8*T6y(e8CH#6U-nQw5#r174Mjgj!%9o`iVVk^`XtOn+E!17se<%AYS?B`XK;*;e~-G-C3^pRee$z2iU9g7QY=zFvcc0dULBrIexRUZ_7)h|8aPi~uM|^KIJL|^G?0J9y8ihxKK1%cls>5GA&{P9P<4lRN_49cpn-I0U_+Vq+_jzoUDC!Ro#aSkFa~kgH`ECxZ~24@2qJTO2fF5=@o?i{z0kNx>1d5Vks!xsD(BF!)ET)W;a1f9%REpm9366nA6SC=6><ltzHo>=`EdN*n8s~>J-nN^IFJ%;K$me1oQo8&y8faEsJfzhKN^3R+KE<qQ`!o)c8@$|j~Y#y-bPS0YA4W&YQ!Ub*cOHE^mvu|!`UOKE5undVBm)%6F~+&6dk}dkEVu4kY^7!A0S%kip2b$_|}crJ@e?9@tl#%B!mLgp!>=Ji~5r8X(0rTCJWHaI)b-u<uF%!={kYqM1Tx_XOB)OV?bQ?OvxnBd_kCzVvDj?CeJ-&c$dhK>JLSNK2Vj+ZhBxv!d1E?!WcVS<g!wx-6&3NL+OvPX55*^)Xc#Uq03Ja#c>fE0Zc9?fmK{J`U~tlNWS*MAbV#dxj*c5`cuLA8MXdk7Pj!57|qDRW++jtY(224HUXB}r@S{RMWYAY*ObhTac2*0(e&f7x6Wkjay&t8L}VhjQFfrNXvZ0qCQyeWI-eFTr4fk*C}>zB_Yiia7`G+L-JikWA5)~^S+x4*3Ix5bCj;1$B{4LN(Y>E{qQHGjekijNtFLyIVb<(JhEm<2H5J1C=Yh2TPyh43|M!3UAOG>UfBNTo+NCd*IWL*dw?sU(zH!ktz3aFC{lEOnfBV<J{Zri4*MHT&`ak~b|Nb8^-3acYE%3LVRBizYZ}Ev~w`D@#ZMP8rC>X=Cd&fxl!8N2*jGSwz<rWUPDT7K1^gWI!*Bg3m_N#JS9rr$F(?99cZy9s^xBva`DDpt(9#~8R;{=47=MQJIriJXplfjo;FPXP`WgyOZ$A5$?VDg{%JG3}0XD$i;b5ypUv+JzmEd>&cqE2PXoUbhh{Qxg)#|I3VfzM_rt|==Sw7vwr7*`5Lm;tEzTl{sMa-AQ@UcL>JUqe6K!-y>98hm<}Oo5>m*wyK4ooe`3s!bYtnyh9Qrr$pr><XRyIctrQr37@N%3s^)<qm1CGc^1Wi>3}hOGkm^K;Tlg*P9C{(DXy}ATJ@YZi4p~z=>EWHIB>33Rp#ku_@Wf<Rnspy<kA75hwn>Ol^_FT7=esr^)DgQ)yDzJH*bZ1mdE@8Q1yI`+~x`@pjan;c!P~8A2_(g{hD0;CFDOx@L-x={uw(@4R?Aa)EV=ju2cj$P{F2Rlqa*h2b|UM5bp({pf*+2~7Y(5Qu$g>F9u()JL<Z_~N7x=>^LI&;=Mo2=jn}nG+RMHp^cEyeIj^k)u6#ifU3hl~NJyT|h2$TlOe+9V1)Gm+KUH(c$iF(ZgaI)_`PFx*!^zZqAn1V1iH!1fD2i%cw#XaS{T;tvld73SNN7KX(}R<zjECMi~`2Q%Oln$Bl|$hR#!l%XXPRuF23fxpiiiRHi6A&^GBItzQW9TCqj}vm-RBcMLV^9h5vsd{ae9y&UfMqimJ%6&s>OX8#OWs7&h-(60Iq<?Hl8_5tWdHxTCnR_pFSshhcb<E6GOv%@1l!=u+3SJ6}d$1xJuj%xe!X#}ElR```}nz%){nd-KNOduG$W=3@O+@d1_o2R+30&>#`$Pn(SCZx%bNwIm|=4ax--icMf(naa%FX6aE<K1L0hz2_6njQ4hx6BcTg#&lfRn54X&|1i_^`V#|!63KrSQw2ntmKfK)-hL<;2JOs%RAHxVZ17Xs(Ymai~dDB5F-D%qPA~-uUaixQP9SSvQjEk*gjLK1Jk@*Q;nYRkdnnfbpcXKCeBC+J{j@BiVAUH)SFg;o`^DdRKv^SU>j`7OY8P1T5S<|0AjsDC;L(KIWpP@^ZJSyK;7Gh!I!2MkBHd`RipEs2?l#oX??)Vb4s_~)C6mw&=8@X3_v}G=Q2EZF_I(`;~*}5-9Ro#HFXlLg`y4P+oS5Vh4JVug+RKen#)UgZWLTHbVOamwuFLYvH-R%{JIC94_-%uJ@?HkGKljG(Qgd|=+NaBwXIlx+6#%l2&B{_M&a2d26>UTx?O@EIw#J=oytxH?~kcphKFfRId{#JTt`}8Wsr}=e<^W-$eh9UqcW`SW(Q1<Q%xDfi+M2d@Zk<h@-4Y=S?*iA0}PBFxXG)z935|uc%xXVg>rgW$0qp`DJ!D-;%xmL(MU5AknwfjyI@^?+TD?0@bVN~S>Q@ZcuGl}ISaZ_;s`}0ydiv`6RS_!nCMas0034U=p=ynqi(EbyGOC3i*E&GR~&!)IE|>&Y07b#f)Wve8+Dp$JJj%760ELn#_sP!{MjyvV70wJf?bG!XXatcFwT@zZsWG`k<os`Kib33VQa+@6@6o89swFZ(cfH?rgFJ!lpz5$?u?M{@$?I_iq|DHGp&QoQ8zpT(w9FB^+_BiXREKN;ww9`fZ;AdsFe#0`FINjFL?H!P%GeP^QvKiWrr;+1O_wQAX;Yd0Jq5xYsj&q3R8!*!a{ceSrJfQ(s7SEEkYm74JYQ#DT4tymB4HJw#+>yL9_)iZ&U@soK=F6u2C4POBEbxrYK=g7!)bkCKSpk4*@0fC^X$4le4a&pkKEgC$A2*+)GbH#Gv33QRHLDmwv>HCC`-2F5z(oD~YD-d!pEHfSoW!Q3<!0H4o=O=A@q`&q)hUgrcV?a*<T+WRhrR?iq~`mmFraq8oi{vOGGSwJBF<x%qM}D*!zxS!qiqoIMJ9>N$IchUx8S`^Ql;V=360uSg5mnQKXz6?7q19pA9I%~R~A*E77hs*AL=5B@jMM+=ir4Oab^Nl;JZz?v%C7GS0h#f8F8<Lpj6AFOuM4E9ROvw#tjNLxd|lY^3g#619vzX|pTSnN|=5N_{}7B(Gp5t`z_5>jzSUn}~fNJMzIu394u{sVIf^k#P>$k`x=#SClu5mzQzi-O!j=rk~WWwb7q7}1$asHGsjQ4GoK#e?R66Qj_RJTg;F*CTu+As5=v7Qiquv^$U%1^S?-f;1%*US7Ffk%he?b&jA`XPZpq^_TpiTm0m^q6N*M37nrnF2QfHH4MG^>rcj19;whZt^5!Xms;ZCD4yWlDH})WWDgi`9g{+^5YFI3o-w=011J>jq0nU9O*?|%N4Q^Xm@96o;+FZ+7_Dkx-4K+}6SO@+sxuyGXk2h4tj~~c$oM023mv3|viZS4X(hUVP;v+W3n;1R3X=Eui~1JXFac4EMqh&KI6+wNJ!jJe9!ksC7@ZhEq9U<wjlIL<0Mx@>J~Q9r!A9ItfH#>z91NSbSD1Xk(L`)|mpQcHh83{&5W|G+APGj?P?Z2KaA$%RBf-|jtR`2V1eX9SB$Xqii^Gs5h`m(I5U*BHhbwz3DAa5OyuOB>b-D{zH2j=E^lV8_7=>s12qlWZz%9?zctQ9>U2`Xn;9Eluc_Ncts|+Yb(^KU#W;7ZpS1>A&2UN+i(hdoi{mx9wJI8H}W6qv}-)9sWO+=$d0dEa~q|z*zI)j^41;)dRKwV;~W6*ab^L&F8Q2W-EOM-%2Ycy91X!O1bc(DwGDQQHI4%;HG01$Bp*qQ;Ts9P*_@CAn_*79=&@TJXcJtGvNUH55;Ur+R9%-1=S2<z~J&0*Vsr8l_tOC>Dxzm8M@A-1UjUYYcfnZ(W3C$I?s{R;O;DT*gq2#SGstC>N#F313@A@$DyWsoFF_oQc{oT0Goi0+<-IyPs@`U1m>L^h1nidh!jIYb9d+a8P(b(AMFYQdbxTx_jH(slBXj1xT{_0=1YXiH;NUIe*+ManO1%9WIVro|x3V2+}YnavRSHEbYdK;cPksNY)B%Jwp&_;)g8m=*fETC}j6QC3)iKV6V3(bEp5t~`RI7`kwHO&a)8t21MF6d<HuB)dng!x<@4vE}VVU5?O4V(h=V3HnV<f^vpq6W)1CoQ5Pt%2!j_K<;aF22$${3N|CP)-j{qsSHIL$RT)C&;@9J<g_j0%_}AZmAm20T{<lO0dD7ThbV`^MIaOc@as+;I{J4VppCt6i9yp9u3g*$``<J7yVDXz?~AVaekUC?unJLfsC}YiZ)t{Eg;|CA)U;?LWZ9F!WD4<>$Y{@4RcZ&44^uQG$dQoOPwHv(t~mQGD?Jh%-Rjs1GK$V8fsO}8d5hAfqMo7j;Uyi|tI^zmDcyp=Rf^gMC_;-_l99&k;2N_8bQ>QYgraxO!w@o1`B-`e&s{W=t`wAzeQqGwC$L$r^5hArCDOl?8b8+uI>7^|FNbx`VzLKyhxDexCV<>Y(vC0lFv8|`3yWNKMSt}SFeDYuP{C+AP*hrU`0BPaWtJ@yGJ%l+lz>s5G!6YR4o4*k`>@Pv1p1Zw2zwIA3?YL*r>PpN)eOO*CBNcGGP8SlZY&73kO)v?;I0G%LJBZ;R87nn!hoh7Ka3aPK4XAU001tY!HzakCwb&CV5fJ|dvXg)L?Jgo6Sa2jeM!E`gPiKqD5Xf`oU4*)EVuk`s7UZ?N?DiW<3n^Z3=(^2=ej6{uVF&M)I(=QOx<D8o#{bC*UmdXNYyx~E?k8e*#D|CZ6EBco>5@piNMsH#K;<-K{R3Y{)}mzD0UlfnHe4oC6$Q|hLGk|PybyPueTJ~e&Fk5Ly%(-opve+LgUiNZ)8SmIId<&!qm4hH{eOt{sSvPVI-@8GJK*~#ML6J;<>6}MyrR`Q#$ETgx(m~fq(^!HBum&Hd{()80bi;yDO?ocyHS%mlJbTsnMgWok$Xkf6jbFaAXfMn&gei7O8<+A`%Cva6q7E3OxzoRigEe)Zn%VoM?rn-%9%kjQdoONpsP0GF&|LX3Ov$*{1zTL5U969_UTTRnYeuj1?ASa%>A?_RcAD!a2Omlhr8Tcsna_M~I@<9a2TtPaxTW`X(~l5mbZq$5A#{{U@j&C`se1gItij%9)ySDzP3@3Qv3soJE}V^as_Zxa)JwtjPdvgLcp<%xVJ+HcWcoa?ng{I(aBARSQ1U3;WS^O-}9;C4sC;)S{O$&Yp}C*^_<D!3?FI^*~iKsSyekg3~zlF+K;-<qU5Jf?l2LO4oYp`UF^e3s3F@XWHK=7}qnYNP&8XHMeJCv09CZ_MvUBkz}&>-gsp4XwM<YC=X@|%friDWU?LFV^KZE7^PI38iLv>E$jf)AzDNMpoeiWNq|tbbn!)&Eqd=*sdzqD#NOP9Q?FAc<vbIq-8svVIS#WV07h{LkC>z=Sq2seoFrb2GaQ+M==LfT3<|7J9VG<5CbkpK(P{jk9Yycv`3lrsuR9}(6#2<YpQ&blgzO_9pyJ1X-U(55G5-~_3R@_>26tkF!gE=LFshSyz)4~8qFY3tLd%H|h&=iT%^ge>;!YHOMN}agy%~Ghfx)k6kVlR|K-DtFlVQI+1?>VfAza&(>sOycq$8w%%npTrS$k4w1-?$dgph8Skf`Db4|7GSJ!nbLmO13*(aL~b9936nlC&NnP~hUj$H#P1-PrM!lqy88>0Rk{m6K~@j86vbjM+*Aka5A3)fL^=0gaO03TS99H&qv@E5=e9B}B|kf`#|G!@$=xkQ(|Y39J%xurJESSP^A~7p<^6?Aa)7KWsz<D9*6PkjUIZW%WUK3Lq-^G%iL|nA8MOU_9Z;juIq?-|N9Og|qcTPn}>fp^t`Zg+WbK2A*^EdYE<&L$Td-2EJDebHVtN`MD$DqABlG&_al!<U%G{rhG+I!&|1n2D5k$Kw1k&=K)Q!3DlWFafz&x@ib>@ENRVV5>rYT*OGCeSBkqB$04}@BXPcs20V?;ArEasBSnQxnmi1dDmnx5U_w~ZkQ5&&*x^ZOD#Q0?Mr3}d_5)zkGJ_j5Fw8N*svxUAXiOHaeGLA9&Ww&`05L$75C(e`E;5q2MIK6V0FYXrt&GEh8~p?&bY$_TbFpT&)vhD5uAgFKQv5STrUjl3yNtEYon4|O!R0`+1Q09{l(dBkX|OiPIxVFhitu1<D4Lal%T5OeNwO7oNFfGy@>YsiquMG?Et|E7_raxF3fSR(?isnN+@V6ALd2zW4V@i0+Msl*nH=tIM%5DI!3Mum?BI3lRX+%MeIG*wLfMN5z%#}=5IS5k>C1&Zqt<Z^5+fjIG`1c`0c_zJOo|A<@98+ASDay4mZ?Ir=Ebp~z;M=Rfs@<oI_@EGD=iT*R*Z`32wa!2fhy8Xs{1o!LG<_p8^H={MkCS+0kx`CgE<(lTG^4x0(gGr?mc_1mUbJ{3kVOx?FOt43xKPBjUa*;$|J3ftR_bJ;a?^a0?pq4;$gMOVcZ!aEyz%OSJQu5Nc+Mt216bjg?%w_N=*Rp`lbr1N^&8-wRQAAsJY^S;hqcsuEaZQRAnk>rst+^aD8&Ehaw3;V(c(50!@KXCvfot5JKPq(^L^DKS|g=?huG{2va4o=z;R}BlI}wL(~y!cO(^y=v~4IynLh`{xeX*SSzxrL%bbMi8`!C>l1^Ua@hruYGyzx5IwO5M0?bLL<I__6fQqp`+-9Y1p;u7@YAB%Nxn;^jrL4NaXgtc1%n@Pbf^Z;82rn&JZT|=Zg6ptEZ7p{k-WTuok>DQ!H5YN@@E;^D=A&a$fMwl)-cLLJLmuv8rV@arFhrym*b)nQrx-dYXnL1GVw{Tpj396Z5U#hGGwck{9D11{$E5&q0Mr&aSP6CG%nD21o*11Yr2P$D!>8=%`ic<u>%U&pdVPTz%<NPXfVH;{ldCk?LDKrlcp^)M>v1eV<-syXv~S^q6Ni`s$^w&I6_>yvWn2=hcv8i5)d?wl*7W7K1O3sg5);raJB@0B%JycDG54ynYjo1pi^T2!8!U=n8R1Z8yMq+=;cTN-D~I9J(Ae%SWwXs#ZC6Uw^YP{NRLc85n10EAg{T5r-EwS>}P0o55^(VtRun{0(5#4M`mtEGJ&w~8ETxEY2yPGvGIyWDlTRulXIkcyMxmc;0sQ9KSM>@AqR;e>b$PuJVyjm;WJ(POc}9B6xN7w1z)4*d#nM7HdN<b^>t068rnc=ASf1l20||t^w4~7*`K%!vmgQ<R+@6P9j!Vcs$U=+4tC&Nnj{8r+~K6~A1cyb*>SefND09N(5bdF;MgZcv0V*t51s!r87GRYcgQw!d|Wqkh(Z+#0jaBdr_e;VO`kn-Nrvg91xyj(L4n@T#(C5ykiE=w`m}9n4dR||ri!WyF~}KS)grCDdkxXp+EWxBoqy4hw5<<#K;)D<Yb==XMuV1#V#zw7;PB_sHpDEIMH|whl@(1B+ImK607`{Xb|vuJ!kIWyQ)z(0<ObYjZPm_tQ8c8ir<)EMD#nzwWcqrZ8P{U#z|*kiaB>_TlJk*nQpP6g?S`(QnEEV{$k!9*`R}w@KtFgSfI;O;mmfIU#wgCwn^+UbW%BAdG+XyUDJ38P^<DmWsP6<VAAl}V2N|u--Ay3pif#xNhhH8;Q&M&gtFQt#3(#kiJtn@&u85Q!x+5h1+HKt>%~<%u<T@>*G%HxZ$-IW^AbVC9Y|mKrpJ#++P<#5prZs4NiQr>CRb3!2w4N!=q*iogKk_Y+1q^^CvwAg!l{Ioe#OV>;ik?S)q9^#|%G`qrc}CxgT+bRsn{$*G>%}RQaFhC`fVJc&)fel)G-OE{H&DP=m<Bzuq{KUbmFOL0*3X_{#${jt(}H@=6hBzd3vW#k7rcwFriKRLVzvrZJjwEy8ns8|P6sMt>8UP|n@}<7nJ$wZQBFpL$`v9lYKbAy2H@R;Z8?=wo>1!)8+X-ti@sYXKxX5vL0q9}rR}do4P_oVFEphilDTD+)mC(p7Amq^)LayA_Vh}TCZQU1dHWJ-(qV*TYNQ@cy~2bO1>iuFl&-gMw4D1)h|p`gf>=POS&%Ut_b1jTv!YcQiGqz@OoBBa{^;4rLq~KbYLTZ7_Py*9qTNGfM>W))b!R0g&1f**e7al_Zh{z)aa(&Ttw=x)2<R2DS}k4>obU;SfsY9nq#itp>gBlCPQ;bzW()-={J!NP2i~}c<{MNVm}R;}I(LR!=>Y2!Dt4(Onqa6UD<n7~3XReGq#mLM)C0*hZ9_PyG$p_4QR8v5Sh^fWT5d{qMgWDMs?CwciMN-Mn&7X6qod=GettwPnt<{Z!>+7<8Nen3PNzFrrniTJL!*4jnBHA%l_)qy#32$pO3J}vDX&puL4r#aTR~Pr(K1wQ0g$69rIta0^EQb6h~i`<q<%CoZi7;hrNCrOg-nA|yJH~V^+ot_(VLH3t}z_?Cgj_pRYGDfmkm%A2qqqNUjH4U@1^+Yl{nh~U~8rtGdCHPA+as@9bGL736aBXp`H*>5V1lRiZRY@G$R78T&T{#oQ4zn#0}u^h2Nv-3*KvgfoZe{KCt~@EzSs-w7($PkHJmXo`Ksx^+p76X}MB1(6Wh|IW+A`z8h#n>eWM6KNC%8c&?cZA>dgup96+qO#x#akZgN(B&^bXgiE3kgI63Xo{Aq)rr?@6cr-gLsB0U%3Q2M30zS*d+#?5g^r4F^`R(e_kn2YukZfQ+FiXr3A|_EBK%K2nZIrs)Qp07qE2L_PG=L(l#AvoC@od3E(T%9MNG&&sZbId>-$AlDQwNB>OeZ>{Y1Byc?E=Yua3||{+-X2;i5al;LXhnm5P<bTHa-E=g-0aXzat5mzyl6>5JMvWLGJ$4{@3EE)TL#BXQM<4T%0N!7ZN!;Fk6u9HTB9fa{>oP@${L<IRm1JQWae5kwvMc;7&xF2EaFv><kjtp1d>T^5E_QFWVE}1d`nXHPSeQ_?O10!IQVZ>C!p~IR%`<#{`lsqC}B?A^{lGh|uf`)i5O@`lNM=*K@RV*{hzru)BAMkjIz`p6F0tNd@>BswKg7<qtrD?lJRWXz76Z`F$ZxpuU>1DarLrBn><ft0Gds>u}?Ajy{^0L;LHwhWxV-rjG9t$$4S}kPG0n5fN#bJ_zkP5MdeaVpJg+&HIDO-Xh#**^Dw&cE)Av=&Df%#i8znlfKHo^?=dH^^pbt;RdG5oJnn76_VzDr&iiB&KfuBjKZryqT|r{<wSZ%1X$q^Ghg)pD9PK|2k26+!v39^>Zd7TqT!yUrnmT{B^<baS{qMBoQqVogw8081_FgD9d0UEHfRFrwX`w^EL+%_HeV_gScb~=r;e->tjd+Jgj7={jRY!X=&C27#6p}SX{ZX-)enkw53i{_e=|M;Fy2TW3Dl?6W$M8?h&Ek5uBEHZtwLOj4^DQyQppVlca7?DG$Yh`qQBlUu^<kRyv36iohFZ{21oA5xbT!i9x-dGi9;7sxBBwLM?_T9K0tTwrw}@GBofx@iX0jqLvU5ACfN1}VWJ#L^m`P=bnn{G<8Psv1ynjlvgks?32&Kz%N4KJkY8z;48D(oC|SE0xVpT70O=4$%{S_WYz#Vh-d@Hpw80s=qjgq4CYT=~-kvxHy#2Dcfdn>fJMgkQxNN=NmQFH7Q&P9?a)z}ii<>g2*rM~e2grA467Umz3KEB41rR*rAd>wJEF~fU$-{`&(evChqXn9~eS&8(ijh<Sjs|+gDV$h|aG}}lpc3y)xPko0h|y#VTushC8a>dM;R5t<#<(pu?}U6M?$ovgzv2oRNc553OyGT6bQeb6c80~r*G7hAiBJwX&L+Luv<d@eicGxLKw07TxrElG$r4cZJs{#}xY2UN&?kWMq+b;%)ybUder-vWo{?#!6mEU-$jYi@GzsP?Yh9Vhl&hgYu_pmhVCJ)Qcb|_Yz%lX&?X?y#(j{g#tU9oJB+hM=JtUuaVorL-VP>`rKvcP2lt>w|NT?~H{5&)mqKiV~{8>=fqHTu&#o#^oKJ-p|jPx2zHhd|>P2_8bZWGZ7^+Vv5tV29<WjeBAf5wzh=Ub!cdPV>yQ<ESmG6X9nPq2i@caWoq>XEVop|-&6&VZ#tC1RoBG%Ld3v!P580?43jTZGVX9ekZC&oMM#wVRI=)(0e;C@gnFQ%)CP%_yHUk8wuRUqG7#I8XSXtr<LW3^GP^Z8V|)dmPJ)au8biF?x47@5oWeruyfa(>4Gt<$C@?WU~er%6z!^div3;Z{Zw>q0-+vg47%W%?Hu5p--fUL==!JB%>W#Y!KNkyFiEc_#m<$IBxGIJ}8K66-#iHJ%ZIJe;{O-1n??<M`W*|SNBog4I=x5egn})@(LnbfrMK-N1GD?CDod?jc_@L?3{4<(-}er?LWt0(+T(>vO@{nGvna=AhLzEE4cKUG6XP7N`q&RML}e%tYs#~6GXOh!3y!Wj@ev$^2;$z>CCVpjgUQ-dvBw9uSBm{dM9XIq5v7mFYLy?ME@~Ny%zDdE2vPIfpA_VjpA&(d;W#UR$|K(8dc69vQOo;>luBn4<eiOKvzjw=v3}WFJ(h?NQgNC!9<5E)H_7BNq<t>-C(f45ZOe_Bgz*&Ym!g$U?82neGu7_bnk5+L#1%~R<!^lTyhAs7Im4@5U0i*NV!NJ=sldWJ&MO5w^S}G&Cfswo~Gy3WMqU63TFsRk&Z4FY-XW_!Xuu%+L)K|L1ep1uqn1+AhJ`4lUZw51(AK}*wg$SU;w2LS$6a*w!aYBX}AU>xc-I6HVy-%GH@pC0DymjzX<6N*{F<HP)*m+#l84fjk*B3(H+rrMOt@4{(;C=GYdSCwGJX%X<`=<W_E$dDqxo*GGt4TAVD>seMnKYG-4&?)SA!ekcO!Efn-YvxX7~)@)LM2O;|9TTpFiK&Hc_yxisV=YuYm;jk1E6-sww)Z~cG;0Wnjwr4<Vso7#UF5=u&I;!PlRQX)D%`~f`7mMQC^tiFFR+0+`aFMv^CvH{8JrJ3~@7A_j3?cRct9GL8AG&bq}81YORl?FT-hZ5D3Ia#C&xMBM%P{tK_0>(KF_C_KWir#&6F*5jGuN{6Su+L)+iUkU09n+X1g~~bHP*xN?9vyp%lX5R0gdI1U!42><f#k7|i8^P5SOdz|e59(lrCzEMpv?oP6(OpCvbRvshNL4<HUJMal}d6LlKsH~Cz&}ae0v5rryEZ!46of;rBdC-KnBnblh$oO3xnbgH%vZ#4Hk>u#ghPrf^EQITAeWHSHi_mMbWRo996ngW{qrjHe7{+;$%>2Km+P|2?a58t~9ZG*a?duNYfP&B$4V*bS2RBncyKqE9%DR0OW|A+ZqcksmJ79<Sv0$Kr^@0RQEIl(xwexN%P#bHw8xSd}VThnITbK`sA`dTJCp`ZtO8;XtXx;7XUa6Yh)O~GED_Z>X5Q^M0h1eJtNt&S8%gs1g{trMMng=+9$ft8S3c~$G`^_E-6o1R-!)4rhUxH?kQ2EiG+j+f`qaTR-$J;Bp`H^>4{w1$ceU;j3UVg(WKW;SpZhL2Yx7c4rC-6Oi7g6hvBKj$jC+=*`S<Ex!4Bn_&{F+E|0X_fMsX0EXlw#^_aZQGdPenGHxeW%&nx^L!*F@(4UG>sao0=Jze46qh&}BmJBzYFcrhdNz48)1cElY!yLgbR9iGdio`?Y?vt~yAQ#zRxp|bv5j)15DX8oxgD}mR!rE08J2U7h4?Y?)Wdgu$G|B4)B1i41n$jZ)qDlpIOP(C?a~rwn8XZq11EDrWDCkLmHPq31UlEFGQ8-;Gph<T%Ne!S})x0w32P)?9{-MM$7kcCq(=J}F^u^W8p=0-q95x4+-Isc1FepuHsK7g7S(%1)rdhy5gWZF9XZqHfn3VKHh^Slg?!X!i{*&nkfhLroGyo`iX7FAlcn}@|pKwg}VOq5?gUvdFo%R6~HY?&VCnzu|<#`1c=6^(Y^6)FwTw}N*{n7k_U`*ZS1Iupdc&b>$;GHCk)D*OsZPJp8B*o;;CadMZH8I$s_Y&hb$3#|OWKa8~eg^<(g2}#c7PMA%!=Jxk*;{5H)ZbqNmQ4tK&(3q1B<Y0c1oA=<Fn`w%Ax*uT3UV^nCS!|*NCTGLgYezbnG7u3M2=fEMzcnbHwgiF>K>e<xG^KxQ#d&zHUgHd2DJvAtaf9H@gC|Ntm>1AZF?|o*jPv*34fe2fd=LWkGrH60L&AC!l(or_)syCMv>Gju<V<y2<><Oz_MEu_SAnt<D=STq)4FI&u3x>wPgMP0}U)29@F$$)h@LtdS$8`9a}~Lz{g_3^Z-KYgf_L2)Y$>%(q@dfD}{7)u>)|Bps?`hF{4FsL?`PR)X((lGd2dPNW2wR=N-_Z1d$ktj*zV*cXR^^h@;6l?yU8IWrt+VkJ9x3%N`^)=u=<;u<TR?Xm3WNVZgEzS>)o=WKg;{$|<<Q{R$LS1&7{o3oa+H>;Q5z_}8vPe-d&C22C;NUOv^tD+qs0k-)MaR}khWN&l9CAT(Ud=%wNY5lXohsh9$A<~orb+C$I@<o$`_UdFF%OHenV<kbPdU&IYYtQE?mtbt{#_`p@@+#E^5!6;y@?`%o~%LW@rRmm8U`vc3S2X%#-7eNu)q>(mdz<X3vqyJ|(G1;y9Kbdc5GUpY(9K{<?dZRT3o&@NUA<#U_9u8AfRFU{WSnnav+aszX{fAct355iH5+4qLL=Vot?2`P{Xm#Z|Vkc+Dt_GB@niS4;Fh^WCj1d0&5Pe5&=6KQ{Ohs9&mWIThT2KIVz_nDHs9vGlLk~S;5`oT7bk47gL)kK*lc+S170-7?%=|Gy4GE9>Djdq4w)vP>iVJ#VwDmo3*}5<-wTsZ|qpN~^+1Id67<j`;@AQ=USg?o|jVnaDh)b&*kRMX23p1hxShPipp)Hti>b)q6M<1h)1Otpn+;Refpi30e%Pw|0N15T{t$`p%>De!Yl55P0zODckr;)D>^Wll!g;Mi5=B86Kc?kPvc5}d3O<#{KzoTUvRQ7F45LmV~@e>?8O@E-#6i<!zQ&K5MzNHtiCy($z8NZZf2Y&9*vOdQkQnXFq5;@?7r4b2NB(#Pgrc!)oJctvg=1qq*QY$*PUgyGpD*ynx1gKdKTTm;L)fI!ieWJ(0%9#*#8i>awCz&MaxkSi{9FHNgDlP`VDvESC=ZOCXLz(IFYPWZUvLNHctNFh$9+4b3zjjUK`NxQZEu;D9Bb=iHZlFT~tUHhnrI#HB)HvRCOmV$47Ge+Y_6dGi?6u{ZDS>N4Wc~o^PMO@HD!By&;?g}S90o<AmM9|l|Jpm(UOA5Q&VLuap0nw?b#>{TkT{7K$;PmeP2L2AY%8%4Uj#|sEOz1Vp8EZs>LDrL=rfdMk?jB>kLGY{x~J=@=kmY6`(kHwMSNgnRntnO0?4)x5yF+jACDgbuhR`c9WZ-H<~W*f1ph=UNXs&wGp#6rRoj{FJ~Ai|(hY7l-x1*h{yf72Vb?J_>;x=;A@k(0wIW6$aXflxFc_ey-1P)zBW`h2<}d^&BGUP(YCJki#vaVj(NsyN!A=G;W3lrM*pmtkax=he7rijs=IjwLia6D-4k}M%k_Bn(8|ra3B!3AaE%cD-bRtB8l|<j7je_Tytcn^9ohKy^5u1lTW|x~<fIJ7~RoWgitZGO~1wfRlohBnqJ}?^!ieheALN9JXPUWBx#ArM-8xCcbZ4*-pv=RFItbr8clv$&6@CI6kdNx2wr7ui2b?^Z>luZRDdk>#M#enVED3ZLZtW-6IQTR%A09wr+d4&ke%#H1XAKngug6;&uL;{hizu}XSn_xo!#1@jxT=ZC`r_57;geFR-M=|yu%9Eo;#29l^9-j#)c3_md$&#@hGIhx7iIW6)9h{&Vhut#3_$0n~kgXz;3p%1IXW_&_ZFIP;LzcLpY)VA{bVry%tJix7DW>hl;XcR?IXi6xW__qKKr5XPMwDduHE{&s;XKc6GHW!wgpP%m6_nAWx;f<nCFu-#s`#MTnbdgEu>;?1C!5}XTB8U;ArCV|Lk$#na~516M@yvy32rLos{*M)&H`m~6oRlgH0~5<IfUXW(=j6oJCimu(mc(vDj6qjm`!=)lul4Ko%3C~HoKiiG&7i@#SjOYqMPWQ=vz=*fU;4c0q=}_fm+iN>+ma}u?;AjJPsjV5PA$|C|-uv0W=h7J_fIhyqQep299O7qegJzX4sHXPy7g%Y-R_5O~JVf3#~}b3N8sFFw$pwB|3=Ok?&;t7?W@6`QY5ifC{S&i@fHSv4@xm*#*r}vLHx&G%^a`A89)CUb$7w7nv&U(!#Y**rStw1PB03HeNp@7W*avJ_pnbRjW0V1r~{Tie=3%m4XUa5Fw(3WE^6$0is|L30;03i9?lL%|1qCRj5KpqD=Id#bnb3rzsD0OL<XH$npsZU$<^&uR-AgO`>1`)aFANwOJ6_%oH6odr&X{{ZOqTNW^i^RSFZf4BZQTizvXTu5c*@*~m6^i(uuzy};TS;re0Amj>SuK0zI0-?%EWH&2jqXhIN>Y#<%hm%t|jlC4o51rk=7x_G1AA(#a17$Mo#G{|)k^8=C%l?!hO6rV86K>ZLhh(K%s3e1+P<Q2O9Lb7R4CnW~dAV4~RgO(|INHf#6CSI^u8FYu|*RgAoW|oBriJ7QkScLiDT)_&h&e-5a=`}kyArk?F6&Pu7G;vGRB-<7I^q_-wZ1_X87i0%+hgD}YCau66QJ&v)e}S}!Sv7b>l~_={rHMvL0qF47e0)$2)z!1z1iCr(RK5_1I|E$0D)bdwi+MuVWfs>Zt`pOs&CUkpf+}4@yZgh!6^tX8dQpz^aFfBTfEVmnvM(v!5LuN6fR|0%`bJwA)B%~HCaLTf*qQ{6zDp<es3IFNB0~}b_=|=Cii$fXL_(3rVdB-T<x!g0b(K|2^`_i}?uLlxg4(Cci;V>NnCK{rW~k!<#vBbm_MnO6khUOyf1nv49y8-r_{7n&+?v#@XMd3kJL83hg|=L^1jCtC&Lw~cj>Fsy_2iBGa}eGFzC!_=n#+0KCP@QKF(cSS9}V2Zu`)cI4JZ?A#)iYdf#Q*d$OkH1Xk+?1B7-+@`TM5SAa#sH1TqzoFEmWCA3z_kY4<VwIMjR81r#{5{8X*EnkaSwt^m`WWl$GVJsy~Hk_Qw`ae!Xl)QOUU4^5&9<%M-<TZn^PC2J&RF*)SxM))t=pl#931|mt{nyAh+6l^k8HC=CFnWS348+=UzMlnadB{bK}X2p1el3OGI*%UK-;apiYDfc;JJaXEk|F-mf%tdbpcq<`wZUiM#sQ$naGP?$WF;usqLxE0Nz8$J34BD2Yq(fCi@p`Dx;?hLB3?81IJDa@){Cct?VmP6za|9?G#x)%Wp)G>4k<8D0Oo(D=Uoa0Qx^FcqU+xrX^KN{>qCo`}#+ykCY0e86Bm{5VV?@xP=?drvhdGXOd7K~>vAt*10>liuD!{BHfp)`FsU80R6rgP6{OJq=gK%<~buCg+az-X_Vvu=24uJ#Zn=PW#HgWMeJbFR<QR*=BAWb5p!*iW<2B?z^I6C}Yqba8^porW{5QCbUt6lu5s1{NwLD{&n2;6tj7iGtx?R@CD3D;r{p)xG(KZ;WZ-bz!rbp>z~sxT0RvnmYl(G0{+M!F;m_5}Gc2H{l4BxRiXEyTMNso$hS7G>{8lZ6Ww9-#?07_~tbBb2PKXi$R&rKPqbMa?)i_xPsuhBN;{3aSKI3`Pwy!{84s3B+Vq14s`WRVS60OBj?9R<lox)H7W}fQj8|9eN!gR300<>~zd%FM-@g7(k1q<eeCbDC5}y8OqKKDpXbYdU$OHCVQ{Sp?4o|G1(qe1K`3Dm~3K<ZgKXf<SZ!GzGab!O(G{2B1K&sG1=IIsV!kA3g89mUi8Ni;0R1MEp57MRedBd*+nP>&KvV4hSxFZ>BazqP<RXHAik0;w+%u#$-|cHw>u6?B58t~H3G(md<=GuCAda3{YMEuv*M!yZx9@|;#19O7a%*LvNG9BpHWe!JVAU4DL5cBGRjq{Mes%DaMcH$I3TEmj!RM67RZ-yL)20FlF1g2j)sK56m5<8`Z!_mYJsE;?7J}&7}P;@$B>!^L*_RO)CzBhj<yYIV{px(q;2SG&pd|U0;Wdc<0s^u@XVxCLfDa(8lpvj1zHLRylhXF78(h+GTHEy6pYxySzUi-=m~UZ=h3LXhBQS0Pkb~n*#hD*W|ospCYaPmkou<TB8+X4W$Bn(V6vT=1A@&Ot5JWVrG}p5P$nCdPxZ@&uI$R%fcH_PQ@S%gGf0XW&jalQJ^+ygdxChsKxpLj#H#|1i_8tsLki9z61<BH*bwyBunde29RgsCP2B^4A<C070s@nb0V~R4$hwC~5``i)41qF-Om-q%ARJXSPJ$9I+s?VejgjEIMM#R*@EpubUxx}<kJwQ1>)b7k2L<%Z5{#C%J!n<w1ZvVJA$8aGn5^BeY-|?Dv<UR(MZS^pG^2_@qD@^Z$&aL{A%{<IO6?tZDqvNB`eY6qaF+l<Hjr{OizLNI!#yM~sL0)T+^`!x5Y^}?Y^g7?<Y<<e2)AMDchk=H*o7t(yVnA;!^xoF0HQBfRn>;GAs6pLi3As+Q$Wom49egilpaVR>4OvQob(8>RweK-U?THZ{{WPM8%Pra!iREyRO4Y6Lt!A2t~&!(g>uHx8JoLw6-QT9HVNAC9Oh{co0%?}gpMgeyb5oWh{2uqJJ`Z(nk+P_CFmLN+>^s82OOIX3c@u-hL*yQ2%L}_l1h#?`>TT~4Wm%OXu+5wbeqbG5_0wqr;fx_eC|AOKp?=!B%OB-CFhBG60YD!Xk-KC!AqAOJY^Nb7o`2^ylPh>8@B7%gpP=K3PeYXsD>K8B!S&HL@+WIioPhgsm4grGY*hmcsR`uppJr$f3(u@CvA3K3979|P7>u%K(FN{&|1pFGXudeUS_6_O0q0pJ`+NJA&r8ikn?qtSex$2=bU?p$CCX+99p=3pbT9#n_JWGQDP#kM|xy(*@5zb&(jr4e;olQ6hhhRjkb4P$YbzI^ew1KIYg_#59VN1`63m2)a9oS$eaz8>yQqnM3I{lmc_PMAmbr4DySo<QuKl(b>;9&!_$O=1ey^~6sa9q>h5u3UELK5AsZyXh>vFG2V$T84Q0JVFoOF=NKm~5Q8Y)k9Yl|+_=;Q<g};#JlvR)1h>Zb+W)K9{whXT?n`NF2jH<a5Bt#h8p-ZIMQ4$OX&$`O%gsKnn@FpcWbm_W)5h`q@U2$)PZBd<6F<>0Ks=Wl7A$nT%q7W@b`LvRmK%b+zhx%<-;zg@dJGFv1acYDfFWQ$eOtW{qsp<rx9Rp<|@cd_1X-`ThM)3u7R?2Gyh{_}e^vRHXk|9!eb=&6!Y@)F#U(vB5S%jSo*TQrI_URC8H)!w*1t=QWYYGb9g)?)O7QlhSgdB1_Z84=&Aos8Z84L!37$FXLDVzG;oGxa%`ke&eDFu_L@tDy!0*}o{g`P(e0AJ7Eh0=V^r0D=8EfJifNfw|dMx!78DU=5$>5N#_5S4bKg$}Jv^x>-G+*{FY1Bq3QJEhQK(ION|>?@KlfFGdu04aC6Kyz129c5Hi{~AFwoxL`-YpD91*K4!URhrex1Ob97PAPc`=oUyrRpMwC#(eO)h-|7z`PV_95?wa$GprYOEIA4f%5DVC!WatnJPfTXc!_d@!3K>F{xM3mp^=Rpk5s*o3ms%Z{*ugF5!uLr8r+7Bep~A(#kV1BV`bVPq--zDbK_>G8yqJMy8}EFZLX>+>nwX!Io{RVu<At+m3~yl#Dz+(2*9U&1zEpGrVa7Dsqv+u9aW}&1>KQ{R-NP*YOYlqHMC<m^~`JMQxKUp8V5AZVO|h~METJ=L5NfK<3?!-3_UDcA}a-n(cFM!+5iI));yMJF}S?Z)HMfOOp}}pQUex2_h6+DH4FHP`R<z{yd^~2JzEE(q#mhJ*~J~eaKYd>I$}*V%|o0@C{OS`IbxFiSg2so{AoV0X4+^q0UC6usM<Fxt7O1QshB8A<_?mb*qdo%T8F!@`hWAA!(EW$0aQzhOq*a13=|GS7}A6zDa13ub>b9t=-8`W^~!*xIuZt`M*E$iIYr7~#G*<+?x-ZNIW)$2Ore~E^Ci>PM{r@IOjaCQD)LwyutBf@`VY{U@t(xzCY};~`Wl%wxJwjgN)Ps<j<l#q#OT0G8#a}el8~9mv~3%~N(4T@p$Ow1IyW8s$h0}+I7ms1jx*C{WJ{GC#6*ZU&@^CYlTPXOX5$I~6sQ>{LCy0*uVqEH!EbGQJo<gee%2LIGvVFo(jmT4VHZpPqWW4uk*hMj<S?|vy2^`oFKDtc88fkP`rS!EAqT5Lxhs;xOq}$~B9fv|V_wmsTMQC3aSCRK<j0OoJR@IPe&*VnT>*H~H7se^q(!v6BI#hatncX84^=FZWf<QY4-9j-Lj<Wl$Fu-FcJ`PNpaeucP6aZSdn0JBZK(CVwYW<2wyw#5#wi*|?B-uAj-NsZNFL5Ib}#|xMIH7}s_;x~r%1M8yg+OwSd_4&A-#~RLQ^ETk5wr)`T~_<0(!A~K>19zK~_WYLX9R|78rD4h#8X7<c&z2gZtxLL}r%Tz{X%c%Vxrk0@RAcH_ju0ZuCEBwBN)`K@~m1_zQATWQ@%q9p*PUD^)cT+4}ZtI*p5gl?jy}IT2FwAx#O1$VQ0($t?z)HeNYGX;{ro#b}q~6oUwy!8qnhjay9p#gzm2&;o-qv#1}(s7ftXTYRAZz;)7lCClA{wPOGWLyoYRAPgV};SRuaH%~?8cs1IPBw%7-_O>RhX!TUl?rjTRYS;V`KR-gIH3B4O4Jx4qg#81WrJL$&<j^;&{AxR%tinkxel&8wi@<jUsO%3a@`+$EBVb%h<TjaVQ|{psDe}mM4rp@Z3Yfm@EX;w%?5fcOw7CNMw&PhyB^ywCAYntqE8X9iN~<G>93m}>fRfNILbMF$BQaGSJQgVeJE3%0j~%29lq4AKp1BhKv5f)}0v$x~8Bc83xX_7aPmr<LM-bed_Yj)j!Bc83spz7V7o2DYd<uk70L9*D#&&y=Sf^DL7jePCOJY;gUcA(%PK9N$Fb+tMyYkOaVJm}?)$7T2QDwj3Nwhf;EM&r1{*sg;NQVn!k2ITUi7=B|#+oFPZzrXN6_v$_Mw?jdAvXmfHj%6&R7B0P6u_nu0pytNl-~p&)4K%vua6ln+M(Gdrs~!Ou|h;)ur||5lz+vWf(X-fCaDTR^Ez11PN;S5WYUcc6_X-naX`V53gFV_^P<H|4fWbSBFV05a~$TmH~D|K7<8?Y>^tm9LI{)%u;-8-ZOakNnO6;vb5J|ciAE}oWSv5gp%1q$NiPl5nXpT}hn5cwq<nj(Dw>W^HRRla!3Z?6>mL^s@vMI)Sk4eGNIneAADRGTAw+bMY4Y=UjOfSdYonGW0#Evl7j+Yn&RMKS;8~>QIW*EC-O)or<Da|;(mGu!&f2m%)5vu&39JHT3HMqyXlXD@RdQ^{h?`8ju(%xL#hddYux`P6WR}Z(Y`0)+TBD(dhB`#q?mF4PFLJa{LMIy$4UUEuly_JMnBdCa-UAWJn4Li#Ac&b{5nuIWr%?(v9i41c!Z;PVU7?e$2rn>45OSfDjZPo^COXPDg(@+0ADKwItCP*9X`VUhSUTCvzvn?PlvHLetG}T74@VE3?4ii6kj5H1*{E?a=qoDaBM(QiQb#CYNUTA8XMXn$g?<d-$-ynB;HH733~*HFWG9ql6TR|%>15M0Lu%DW96hZAG>0Cuo6WYYU8?vutT)uj=9H!PPeE2fCwtfJN@I})$aWWl(xO&GCmSHHw#y{_OD7xQ2t=R4D~RF&^$I3zMPD4$2GEuQKbqyCaIhp((C!x%I@wT$0ZbtWVi|&DHCbzs6#-WC(5?o=>c$wM=;_HMKo9m!ET!6Ba|@x94TuZVIg|yonV^A0GZ3c7P$#>DGK@k4(U_#pp<ZKR0KAaFdkR~(acr*u*-nNS(?g=jqF~rhw8n-y*}H09QnPdDWN)ft64fQi>YjvBH#C}1xb9i64jRNB(5gU5oJ%1m^fWa4+6B|n45Pfmpc%S9(pS6-&7P+D6_HZq7oE?5(Z;A7K&ugr1O<wzcAt>UHjRlPe3J!%78vrg@t8w<Lg7MW@f{U2d9;#j8UiVOH`F>nz6M1M@IynCw65dYz^Q%;Z8m(MZ`foEDe74V%fMqdVL%PsdOmfsnW}=XPJJ;kn>z05`%_8E9j6VWwlvK%eEramITp5$oCE<R<`5~}K#GBnAH<=hw@UKIQ=?cl+mP*o8VZ_)htG-K(4Zf0c6Xl?oXH*|oJb7^KK<UvZjp`VU`bA~$!2!#(s|54lhjBqLnj;dr$Ves_U~awnnb6EQ<>5w(%``1TRtNOonpEzA{&_fu8+-96XONu?;f9QQ_vffEZlpug2V(ErA7>nnA|a6n)d~;+mgJ;+!7sO-HEiM2WT(+1|V3#RCykp>+fumZ9ZGO0MP2eg(98g9e}iqt{8dJn8BY8m379fH%Q#HylD`yvu=I?_JJgA3CX6(fR3THZ`W%c@j}^R=zw8GKEEf~-Nc*2EFv)?W<p+VRw8bmKs+j*vQ#S(utjdZ**vB6rA}w$!i3Z&B*-T;uAI04zagn3rgjG(^mdW00d-cp!2{DPhXKr-0a$RXSUJ%#u?rg_WI_;t6jAHn;MXuC0jZ2uC&lQH#D3^^4I~@2YYapdiJy`{dNu5j#oXlH&SVb|2~yPz8c<vbm~psd?c#o@qjXCT045W4MDL4zW~@k16VGT2l{K`7^+q9qdMtfw5ZQpv7=b|i4Ma9X+Yl9E)_4;<rj-+&NN`=d#4}4V+Co%|fGc1w^F|x}ECzXiBEWXi>vU6UW4);=N&&~oPfTyCT-@BpyMv#aLSQu9pBYp^W?v%N8N?25<0zF<$!bzZZ;qa$;Ebg869^Er)5){No-&Je6IlR5g))q-$w-J{<I;xV0d{B%la!bSjsw>gFg#fn-5&kXo|tVjTcWnW1qDDh@;nNUl2y860UDDLA7NT677a0>M6ZMSBH)CiO$gcqJ9unSSw;6OIaEqH+vparL1~1x70)@6(r#+_U4($0@OfAaQ2g(D&k;u&-l?=)*%L_`hZ6L}xgZg1?!{@voRx7wQUcIXkc2t<E^_HfqoC+7-#>j?N7t!>^bSAA!c-54E!`BqKwZK0heo;tQ$U2t$%c>>rPb7mm;^^zEzB*cKA}ot!iez=P<avzn6^~B#$%?P$iM(LxY0srViUs!UXg6NT|E7*1|Az=eW+2i@QR&VD6l<|Yr`nTx=d!>d{k+_DZ@ZtwwJo_*kNtPzCH2SFfDPIYM{GAB%7^{7}?=dv+oP%PX<2U94q;s|LVV9eDqXrFMjsffBfvlNAoW~|K!WBUVL=iUVQuy-~ZnKdil>k_`&yn`10>Q{^!5@-pl`8UVQZbU;O81zx?Tok6!%8r@#F4i%)+3+5h|Wr!T+w>=!S8@~dC`;@4k&^3|`t`10lFKmYZYFTectkAL>b7r*$`FF*Uq%P&9s>eH8>|Ln7P<rklP`JX@j?5mgmr@Xkm_~FZs|M_2C@P{A&%gZ1A;Cp}lBh26D?Yn^(&+E^!{;ccIw*K7LpMCv#tUuFj-UI)A{8`qYb^Y1apZof=uRo9V=M!(_U;6o%{rpQi|5DGtl=Cn7{7YJY+18)u&*v|k|Kfa$^F7Z+&Q;@M%x{W&{KY5#_43P~eDd>8Uwo9dumA7<EA#d#s6ld;5gCOg#jy<fQ2+<?6rT``SMei!q6!E1KQz%qcnPmg$_|>>8phWeO=tR38^BBYpF}^v?>^i#<MAS8m(m-eEryJkGB8c^Yq(8Feu%K9Rs-&g#)lXY3R+N70U|+@u2lsWH-=76HFW;y$p}!O-;eDq8i^bRdfJC9Y;`OsAxv2nV0zjjJV6db6~hSgB+icRY&aH@%g}lVc|ndr%p`WxS=th~63GbWmI78K2cjYjvLaf!3~8AZ<U<bC00h11qQ@+d?GLyi2_qvK;e!fn03s1usPho{H+IDje&BZGJN^9gKlZJE{`vgUtG2voV9fdk;-n`wP_rGu_bj~SslEEQbDjIf`~wU8)8GE>k6!-Z@4r8ncp^aEw%d$Kw{e^2&aL05e{ZlmUi=I1#OB>@U;95d!u#;w=2ia9%a31tl-F(f_-i+X+cEAp<VSz~^80@?gIh#_`3tj}ng99Ye_j81W?KCI{7--VPe1(L%fI=1Lf;d4!EMEj7ytP3f1ck>{vF@VKW>ENr_5akE3H|3SKAG!2PeziV|CLruqsVwTT&_o38X5+OxbHZlGXDFEogKAFx6>3yDG&F)DGyFN`axq$b%TRMUp`0m$!%R%eV>VA%jR+?t8pKCz`k5-=KBNfr$`|w$~uxplu>;l%$<kK424Yf))pDKzc^|5zDH8$DR=s&5#^ZotqE}fE(~ad}ULH!0QDM2BHMrD8~9>#CoHp0R9p(Fvl{?%N&g)T02ZWW`uEBwK8<d;sR+hB4nD7nJ08X`Q&O9t)YP@WSb!elcK@Zg1w;+fk4{8+JfCWv;<c9h<26q)t%{H+FW+2VS%Kq)TfGB@m13#g*CRrF^2Nwcof~aO^9sLKDh!_0ek^6zAzRMHv_S==&jWC<Pc?^HDc{?lUrI|dlE^ZHqTm(`^v->>&EJL>twtK=~CC-riPj*B*r({<e!_TC;Y)HRF@5m6|X>>W_HGR%WL%Nnr88U4?uJvsSjO|%um4&-#qD&yvO^|#Nj|d`_JYA<GrFODUll-lZHaL2%+QwfuqoK(F7Y!A!rPY%=|?-((oZ}n)?=MrM^NR7e3zRO|hJvCjh^OEhOScEGuY@l8Ao;3mj=BbTI~V4m!&@$JGJ>P$JN4%0gS>2NWy7-oz_-ti(34AB%+C=59hz0RThuKB$pvSp=$?N@449hYlSq_dzIoO2iFmDhMplK`y8waR_UGYe56G?-;S5`d{&tpfRU2D($y0>BA1lf28$Tm!ma!o~Uc<dP%rbF6**^=aK#Uy&gh0@`z8Z%Zhhyv)m_m_yi&RhwGhvKNRID8GHv~2#;Hemz@6BJ;zHZ=>=k13L;;{tTTDXtlX-a(3@^=8CIgfG2@#zzc(WXxj&s?-W`%0z2x}limrh&xusAwR0W2cDLj4N-?f)W$4A5mkxYl6EkdK-BUDD}2+&wNK(hp<e`payOu>Bv_nx(?)*SA1r}Nu-Xf}Nz=EJzcv-&{0`;41~gPXn>St2H3#)rBqU<2ZEV=4?h6p|9i&Q5_VnLI14*qFRvt;~3djxMikR$=qoS>LXbZSz0)?J`(JJjBPKg9Yxu-gqXVzKDPEJlY%smIyc5e!b5wPZXwqh8y@$$Yqpx1?RjOi{f&*JdH_xT=19JkXNV@iRmgClIOMIIF4hJuh7>;bca`HlLDrXA7HAM6hENOz!1a_&I3Fn!U~j-&!KU}<^-#tHa8C#%~tg$yujjS$?Np(azP?|X=<0wZ3|U{_I7Ls)MnzT+~md;V~5v~WlzWDGXEh;L{Lz(WWD>LyTuB&ApU`&_-#0j#bN464NV4uxXif!Vbp+o<{xz?;d8SPJhq4(il{>-_i12CM_+vaO$8nd`Y%cGU^qDBCM(|QAW)l8ep3Hb!7aY@4yrkAdMoRC0wsx;P!R&ZUE@ULiAxH<Sc{1BfL}v`!l}NrdMdM9i;<Aa0)Dok9APrVWQS+Odj!*_s9VLBL==_gRon=Uv-yOxG7$~QVU%#H(h$gCaKMp(zyTuuSG$FJP4H`hR%%2{3W?OUh0#hKIUG71On~XgHyEQMQZU^qM_jPd%^EV^qS3T#f5*RSPSWTt*Ju!y!$S<6NO1G*h<}3`IlXnxpe%iLL$`^}p)D|vSPpnr*&<q^&z6}j@nABU7l+zC?c{1iYIP`Z3ZGT+rAEupDGB&%*bNL1^e2b-+1-TT;84YgNC3PA(VBR$QQg(&$>)*=lBNaJe)vl=Q$1*im>&?2TRbF4I|V|7pq+z#8&5M@wsg>qATXU#5ArkVLNLFU6}d1E2l?afr5UDOf#Q|4@w@3Bi_$YH<&3KUi+Y?QSROH`b4TH{Tq6Ne+Yt72ENjx(;_Ibq_keb!Wv3ZA9WPiX^&T`*^1==ZVfZBg0pXJwyTG<-V7vk&%<^U$%)tRa&i%n*6B0IY!HCGgK<~j?-DJKPP^iI)c@Z|i^=|7dr-(-Ve%(N%xB7~b;FCmwa?>To^cHDKmL@RlKAC<P-45H1Jz^cR0IK;T&I5)6fFZ*Um!z6eu@Av~o<#)5Yc$%F99=OI_~VF|WTQYPh`3K1Z)R=wa5h1<FpTnwwB&y?sfhQ4nVW1e@FWnvfSkl<VK5y|OTJ5sK1rMm60ylqYRqB?M{x&)pEnN;(_Byhki&iKhC;q2Vo_BwgAM7Z+moN&IXv5YiHwRSe$qmIlft%(*_G9&PeqR7BpRn_ElV$$S*+UvTMQUu!<3a+hS<7Mltu^YE?fs}5Dnygcl-}%$Ch=JLMO%zQJ9;;9O)KcrcPYjx?B)<z)a&VfucpKsj6Ecjnsq7!wPf<wH!l*85ZLfX&&Fs)HXoxX+>xTGW&UY0(F^ZsqMLe@EPcjP>y!g>i9ZB3CA=Wo}VPzQ|o%k)vtuh^Eb5{V!#ktqcqNV7=-kq_2NYrwW;U#ux>UpBIf>a3?s~k{f`ef$~`qwUVzgylDr*rgA-RHODJ+S<-q$@ax4%RRO%3{x5sntB$7$qdD)dAU0#oNk}saqx@^%4(OH8Xp*HgHK@a)QWY6802WF)1k;@b&JTUaRY&6cBUIivIm4>;eM$`^Sd#>CeletHSfb@i9BCddzBn9FTLPd<QM*N!+awvIiOln`9I=NR^xq{<b-zS6bSqTwUY=%7PT7}`wvC0sklR&YeC@E5fBhsRQ;0W0Cpo64FEg&kJik}j$q_^0u^O2PXM)jt9&$dnw)POKei=+(Lzc|zAdkhcuWA!PNZSSjl0Aj(kpWzX<7||=qQdrWyt@?Lf2S%Y*r5yV;6b5)ynPTp7WRhb*?_0f>tfoO)9TC-b#@VL`#7lG!nj|f2dJsHA{$e$n<Ny;>5dd(TFGghCMV-$hDe7jv1DVTSZwo@j7G!ncJIQCf*fO2Fxvx$Iq=vjweaT_xX@})sa(KECbi@ZmfuPjn{D`qIm4oBo7F(!kF&9Ta|6Q3pPiIOKYLV!Qz#wfYlJkaJcW&`0IfB|_dk(#r5fh0Akj*;3?l?CneVAXzsTGuH4%s*x5H3ADnToQs604ZDhrmHU6eY3>R6j8e+aeN4(yi$Vu)Jm&NKi#_w5<XbX*WpzrZND}56RUYQinjjNB|IpI!pF>h{G549)LOGpVi|G4OkuJRWj)nzP<{*6VQ@hmyK9~G+-kIfGOe0an2&w10}`FM%fPPgZW#HlNBB*ziDc%e}w57+oEWJ6GEo&1=hDi**MRt)$zmDPtRIXcifPqJ$m{pZdJ_VgEqn*Bk!a_Vn7h#OMCEo9t6~~JvJGb4G5>}+lIC`UrPV>Z@;;{_{V>UM(b_6=PdUw?7R8tEnhlwmUq1RTmN*e|6Z>D_D|pM|7Xwn;cY*~hkDs`Y4a_;pF!tZ{aXFGyY8*u|9uNL-|&S;z&QuX&-e^a@8s@3>$0w;ucg0{rQdyY`S7ke0!#VBf#ombu3rmZ3ttQWg-4S5P1QtKE8<%JTK`)AkFPI;?&}?4rBm-e9Y=cYCzby0Kczjt{!@AvMY`^o_n+!$Z>;zFYumzG-GB96tbV+{UhUf(tEV?sf8(?4^&PC<-dKH{Bhk3?<@KM^c;lxxe)IW{V0z=bR-NkAYug*w+uyj}H$L~(4Zga;e>mXWyTM>uD|X&a=@B`>9yg#W1;r}N>|?ywcD*##L&$5r<;ON%LH!fAnA`d+$R?zClu?Vq270XrI~Q}O1(Z3^@EPr))l*a9XI%qSOi;^f%OSLt^0opT!c>5**L)Xgms;~<0cTg$u%GY)xt{r45C4&TzJ?ZwVnOkyyX^G`SI;s#7bFVMEwKJ`ex2YG^!wHB2%oLh5yvQH&+lC~_zE`PRIte>MF9Jn3}zNs(FPgrNIf71c+aMQ*&pEQL4pQF065b=(z7pJq#7uQx(6l>Jcb+$K{4WQY7FmH2X8U{hY~)*;^z7H94REUR(rs?ar;noi|ax>C+%&m1t6*gDFPWLMXjEm@!hO-LD_*gU9at1X$znLz6=Cf{2;?-eWC+B$kFQU*~<d4-cfE3kRp@{tV2RQC~Mymm#aQ|iXR$GroN2_mVI|m_O<M{8$NzV^mx_o#ZqW2bT9xh0AA}~D7<|BfDFxo3ZsRmsPsdDQwh@r{3S)g+id-!9$rB(+7xVBypU8tX!QruqriEF5aoJ*O-|3>>>()_A26%PxNy^`F1}eC{mGZC!FW3_tY$5W*DnIDT5BQY0Y4)UU-&N7_Ta+kg6(Y~k@toVz=|M9v9$FHP*%80L9jXyLRlZ_+iyZ%G2|~UhWu8e_s#V6ja~X?59Q=etscYv4WzwqrZ#VWvNzUC`=2@Ke)E%+3vGDySFV!hkC!~#Z4n!fq^VP|R}qPV7lOmZNGQe~Dac(7<;S5|xR`Kw329M@pAl&BXMuNyF15y3NT=n{VXjGs7*t8J)JU+)cneShR8+_@dD#EZjnLl_A*o|4zoXXTV8&xd?hodFJH7zCJF@l|-|n&l)%+sd&D&IU2E~o>`4!KBNY*Zg8!$Fv4Hh}Q1<yWk+&I6cWAQN?Tnr>;p1o|^6f8Z0mbZm1S(I^T6r$i2^gn2o$VbWukbF~0y3&R}b=l_u*S<s7YxGEG^gx32I0m$#R!}nuQ+kYYX2OedI<M@@{>^=bMIrJ^`}2cGqZ5Mwi@^ih4|?DcJX+G_*X9JYJ|YeJ9|)VEEk?rrK&J)?GsN8O)a-cS9x5mB_Gl;Q0mmzFvvEGS1$!J9qT_h>B_q$2A@3R^8s2~uRJ^$cv?yTn3JfJ28Fqt~jPpF&^Ose90P822H8XUeF}Vldq^EX7SVm-Jet=NZK&=sRx4qr|BF@F{Zq#~TqsJY0+mY#O>oCV}dpqSUuw$EN^s)HDS)Vi?ee9yPG#<HX&B3=2)zCf+zpGdYpRu4RBkFNLIjkx{C7sLL{>ZX$nim<ltDJl&jDT7WDiLzo8tyDe_YPH)W+2__A{jq#2bbEIq+p;79~w{lDlH%JQv6Lw@X%aB;4<>D`2nzmNI^h*-nu&?P6NwgPJ<bBnbXznrjJpE*>6n?!&Sd>l07U)H$?N>Uj9Oo>hEyw@eRh6Z#8<9m3tsdgzlH)kAf_#imp}(*oW*bHWbu*6gKSo;TO$j-k!Uo79AYf(q!YM)7jOLl!OBvUkz}~F|dy4-DHFhQZd@DX*_>yf|`XA(khd|@5hm#Ek!OgoiaaEb*vE<hCu2R1%~tO`O9L;goafJC?T8{A{dRtYu<a~ao58;M+`>`x752L#<Oadgv!+(SDPRk<1HQ{PB6enO|g=0n5x1k*Vgd+D_1suUGMLXAg}dWkrFPaCQ8T;oG2|cim^RkJm~}d=mlxWWcsN-F!Eh5Vw8Q)Lr^n2r=HOE@m+Jof^%VBGv9ekEAsdJgn)OfBag9W7HBoqwJf6I`J9LDNY0IO47(|i{n&S%z;K+e)uY@;s<b7_SubRiD$e-4<M931vPpxEa~f7OzNl-}e&lm>rNaGs1+8y9hn{^#T+P()_GQ0)IC&i!i$O>4Ck6|P-kz4m2u82S&qM$@I+~|zSc8yAR%-P@v=*}Qr=V0)XJ}jCkcuc<-trQZLN|5WBednMU}{*8@d$ne?@TZoBUHD>O!$Y@+o5wSIJVXMQ4hs#b1B#=hD75tV;Qz#D4~T`Q+U4G$~}nAvy4%-27PVX)ge@c6iwCT?|~SaF)fI`7w|lamQZ^_ULQr_(57nq_ejIU>M=XcS5&!1G=F?Vb0T0p^ml9?_D}&F8(jqJ4b^H}>DV)`n1hW&StSNGv?yaf7*`ngP{gc6NJ-KaR}hh`ciboX+Vo6TR70oeh?&mw;|iihGygf(-b$lv(Q+KfPNm)5ZpRTnNM}_Q%XyTBABihv-%q{WS@2+Ds&*#*Px{%a!=cxkcFQ8<J@K2~@gII5t|<Gq6l3R|c8X;vsrWhJ&~^(YFJycSKfU77lk1+YxN^mnw}~rv={TYXoRJd`HMAyP5RQxvH+D;bHOJAsFKsdmebHHdkjjJ9f6ga{d!_?;T`wd*5A^&v@mdi`wWYi;_%l~Q^!kywG89ieLJ9QHbN&d)P{z^?F;pSI*e#ZjiNrw?oxbgXaSFKtzUEQb;f&Q{OCx~KyO+=-r#iy7H?$z>)$aYFWsw&v`w3^oakGWw-hsLDSlW`C_UVyLRm|3M+sC!TuFHPAz*6po(9j!TZP8?sl6s^lxT|4L8}HC*V{Rj;8;L${%t;?Bgl5rooWz)f;{Xz-r|vqV$@N+A5JZ{K^E>U%EAINE&rVn{?%G4k9g8kJ-;5=5v(trDdb&AA?qX0H1{&xBw?`5drKrQ(pkVGeVj7F1bizK~)ChBCZir5X4Ob#4OZkz6<v<Se^sm4#b>ElI!JrksQYe&SOJAXG=5$yJT<w)BuDn%Td97cYQ13obrYX=4Cm{_}?lWbWwK-_6eCn+3DCYO}V8Svh5v+Ds!cq%rv28^eCQ?f;7z>q-dq@1FLoY_z&-`NU8H*a_`^s2$d@;6&GKIl%?6j>PN5PRXG8PCz^?`@Z<N@!)mRA267sNHh#@)8f5-6&bRIw_HUuzg`w_1;f79JVJ*mU|j=y`H>!83NiL6GWrcrWLd4jXIly<gkxy6m@!E=%k7lC`-Oe*YG}V%eYlvJENe3MtpZS4g=+%DW3G`P&!Ae&1P{*XF)9_Xk${Ttc<i!dEQ2V%a-PRO*KrQl8$cZ~VI?U2sL14=BQ5Quf2wP0GH>+wgQ9sn^2S!teFMuUU^>_xxJ;TKL(A^L5E@<tlbPXV=2l!hga?`e2iichj7`bTqDIuVp`!WnXg*yNpe*r9arEpRUXPCf0t<3oHQfwI0x0LW6yvo>ERF_>3vblDOacUV89xQ%1$7r-!b-)?89<OVf0|A3A37&)V2}Im%iqjpJBElZFcW=#OczcVtWUMFB*&f7GRY??ttxGt%bAz$8Rv)iQ4kA`cHOjL0HF14~W6j#7J2^P~-yxX7e(TP=Phq$=A!w%_vIN(d#OuUlGrizYWjgS(#o{3egqmo&-&*=RIBM?3Z`i3)k94mD!nDsnXsu1o&I(d6EH-E&7bBsO*4)iGT=yzH>cPOk?<O-}*0#QuInAPD)`wjU|B=bq82U9qIFoyH1pGs+z0u83G?ltF^w*~{jJOvBtXAq`UIUK}H~ODpWF#mY-?`^K>X&Rh~<g$I@`^M1_*B3h(*C&#vS=?+P%t*gcAD`O|PJT&?YbPuROLkG&Eujn|i70P>GKR|w5(zxXqgqsL#4Gw1+_5Dx#pFXTA=jol4Iq9`d>wHp?oL(kTh4W|mIH7Rf!$}Jzk6Mm)EP1nIzE~bSq53@P>#?2cX<KXC`eE+xQnw|tMxN07T6ieTR32J5)dR8VbtdP82=z(hozXJg-#+)cf{ccs$0MA)5QFJEr0FvZ_LlCpLmLUe`9sF1alPTbkG%Ks*sL8VpW_q@-bSmk9OL@u3;EQKn|Hmm6}eFDomptU&gAQo|415A?iPSOAuZa2vp=KCw%1_u&vXQJ=+F$wedgVvMKlh7srB*zf&Zw8N-EPlD(j5J=$)0#ejFo5Tq&uKJ>U0VLxep)a4;975_0GU%p-p0?x&K_{4fo@+Bl0xpL?mg#Zap2eWnr**#FJi4N`XabKul5L*?#8%~~#Ft{An`zRwC~Wq!xOr!D=FtP5Il?vZ283aThOZux?a)4qio<h<X<%s!Rf&d6dT1e&k*<DX;Mzj!>{?=$a;?n9Z$`rS9BqMCZI`_oa=J>AH)oUIZL?DBOloj)~h&TTTYo_1F`&2tOg7oHiw{Zq^cQqF}N5BFmkP)ZsBou9tX+<w0=oM*Li-iy+<aXL{XTtd=gSBy|vdX;-5Oh#V4W51^ZN#C7UiAdc`dl2+Dzpo7u*`=R5E2XdxFt?lcccmz^raR6QjYK5pQLj_^y5v8Uh}@02<_<XuN<A%<58I(|n066+QukB`nm!NanHXDWRPuva-EZxI;60E3Qcv;3ew0}-ojMyc`L^c39K+P0hXc*nH}qbQ2h1^24_6&)gc&N5vhI3kVtGCnIYQn8qp%VBY4fzkxT`(l$<>h(De=j%F}<rzqeexeBwnd?-jfm8%1*a=W_#t4Ws#Drt7qFrI*?IuCE7FF5ka}lGoo)1HPTL7Xnytia@Dz({e6~P_A`_AcE`%B$2Rw^k96rXoTS!$MXBhVqN$fqQOYenG#kl^C9Y{eqPa5PJ-p>A4&x~XC3ua`=Q}<h#(x=ipGOuh*xHn|u9&rYi&koy2Q$0at(ppr)MH8KSA*zd&5(9%iHxeA*QG?!S}W!4v<sS%s?$S_7UxU~^4`WH3(xOs6c&q%EWIM`9oJRqksN0OyUgnDY#w9Ic6O4#Q|IwF&N%rnc{Xq3(iLq}M2}aKb4O&b)U)=VHN0wIYAf!2ZnvcYU-ydb_Gph3bP2Kelw%Z<eDgJ}n42igO%^Fa9?Tt2p|JU1X}3ObJXc1yG%yX6Tt*r3i}ZkIUf@}c17De0nT|W#+-RN8@xZiVu5&Qo>Cu8{2h9%NoHB<Qx|t42)YLGMq1Es@+MaK+v+2w@Z*APlSr2v`L45PVUu*VO&VX47G!fB{)HzMcEn#gq1Mr@={O*&Hrw=PFczS=*k<+CMy;l@Y_2tUFA+l<`;5nvmKZ^)|nptpb^zreFn~(G{!%WH#M2~p@w^<(~jYjE8D1~ZE50BqgTa@tgQJ#<U9#(vf&$=O}|J)m1>^ICk#b%xHYSiN}xkm|hpHVT7<SVtz9PBVo<(YrYPq#g=jajkf6c;$NA?l`BX_jZlTzhktjwME+@l!PKnz3@$j`<ObF4SvhU^Fz*{IDZ^_y6iKVQYBn%&6MDbbO8~cl{eKWv=M)U5y^~cc>k$1{-6FSN|l9{;J!!zsl#+EZ6t+&RFgDAJS{XmRV%nPy2q{!EPLzG&0`#+VvIi1Ao*rk;ew_TzhV^Z64Y0eC?E80rr5w+#AR<lAKN5j9L8Y9`Fv=&VAhD(>xi@9%{lF<LsyJ7=!Hj-QV-=8{m$A3knKvFQ@(CT>00$yZ+?&eq)!l_GiBfZ#?b!UF<vRyjMfrc5JV9)XZGw|2u!ePV5zQ6horz9mLw1^rdoMN173}-ksWK_AoPvQ}!DfY;Y_g%H4+<&co}^1&@2|%(Ked8D1?zfms618*;jzV4}Qo(*hbeVJ7|ERZzLs|2Efu&Fd>#DkYOruV)=x=uyh)$<qo0=F^i0ySpVvkHvPvPUb;N(yT+o>Dg6;rk=5F9<sgl(;sLqiD&5&-!C`>KPs@##2iba^H=wbQ{Nd8D(3HJUR4wGvGcY4v=D!6^?5Uo*I+GkjqTO_90R+Kr_-Yp?9DwM_U#xCU%R37HMg`>U$1{ltFJy;+Lp`O$^g^8zk}7cOUCFuzwB53Uja0y=dcDgSv!~*9AL_s>-r(J!jr$uqnM%e+V@AO+@N3czVC}FGtbt#Y^FvAK(j2vd)enl7<a&Ds;%yil(K#9*|N}WvyjL%reaP)^R}-d3g<DL3m2Ve7F4~YN0!a|jFqR!&YtlfUg%UD)$(#9PBVwx?=F6&_4$Q7=3zcRcRyJ>sXF9am0C~p<T$az``C{A<PXqc8Q0A9TK4zYd!1dFnGx>`M_&$%jRSk%J0s@hGgtO`N`_(0VAt32kcl16b#UNLNPVAMWPz~eZaMbw&Kt)}gpPf|@cS{2n)dCXWwCC~C*14UoMf*LG`H+HKM*Xxlko;Vf6K>%-!WvJyAS$t=PoiUI#yF8?Y(S$?cZ6l5GThYS4&fPuM5wXlgU-w*SY>oP0s*zB+Y(IJu^m$<vT{yd3;X#?3T-icEw+J@%mFUtMvODAKyZ$m#$LxTK`)AyV+{VkF<QR@8MeiTK`)Aoy4JZ#i48cYyE5eZ#fR-%dq1z?D%u8e~o-TFiW7zW$aq`gE&R5kn(4B8M~6lYyE5eYyEGjc>2xl#i#%Glb?L`^2^UZ{q(0VK6+76FGL;S$otlg)c-1PU;E#S+l!xk`o&kD{rhL1{`BRqKmYvGFJAumSHJ${Pha{@^F4m+U;Nc?z3cCNkAMI9uRfXYvHg#_9Rqcxo{&-+`8U7$Z&N@th5"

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
                            for ri in range(len(ml)):
                                for ci in range(len(ml[ri])):
                                    M_mat[ri][ci] += ml[ri][ci]
                        if feats[v][kf]:
                            mr = MR_int[(dh, kf)]
                            for ri in range(len(mr)):
                                for ci in range(len(mr[ri])):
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
