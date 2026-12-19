"""Exact density certificate for a (4, 13) forward scheme on DNA."""
import base64
from fractions import Fraction
import hashlib
from itertools import product
import json
import lzma

if not __debug__:
    raise RuntimeError("Run without -O or -OO. This certificate uses assertions.")

W, K = 4, 13
L = W + K
SHA256 = "460a60275799f4e39fbdd1999c40ea2d584704c46cf81dc3c9448daf834866ac"


def least_mask(window):
    """The first letter gives the most significant bit."""
    minimum = min(window)
    mask = 0
    for letter in window:
        mask = (mask << 1) | (letter == minimum)
    return mask


def f(window):
    """Zero-based start of the selected 13-mer in a 16-letter DNA window."""
    assert len(window) == L - 1
    return TABLE[least_mask(window)]


def check_binary():
    size = 1 << (L - 1)
    assert len(TABLE) == size and max(TABLE) < W  # bytes are unsigned
    assert hashlib.sha256(TABLE).hexdigest() == SHA256
    assert TABLE[size >> 1] == 0 and TABLE[1] == W - 1
    charged = bytearray(1 << L)
    charges = 0
    for x in range(1 << L):
        jump = 1 + TABLE[x & (size - 1)] - TABLE[x >> 1]
        assert 0 <= jump <= W
        charged[x] = jump != 0
        charges += charged[x]
    assert charges == 2 + 5 * (2**L - 2) // L == 38552

    # Also check tightness separately for every nonconstant rotation class.
    seen = bytearray(1 << L)
    orbits = 0
    for x in range(1, (1 << L) - 1):
        if seen[x]:
            continue
        y = x
        changes = 0
        for _ in range(L):
            assert not seen[y]
            seen[y] = 1
            changes += charged[y]
            y = ((y & (size - 1)) << 1) | (y >> (L - 1))
        assert y == x and changes == 5
        orbits += 1
    assert orbits == 7710
    return charges


def dna_histogram(table, w, k):
    """Partition a context into its first letter, middle, and last letter."""
    n = w + k - 2
    top = 1 << n
    counts = [0] * (w + 1)
    middles = 0
    for m in range(4):
        # m is the minimum of the middle. Every unmarked letter exceeds m.
        weights = [(3 - m)**i for i in range(n + 1)]
        for mask in range(1, top):
            weight = weights[n - bin(mask).count("1")]
            if not weight:
                continue
            middles += weight
            # In letter order, endpoints below m replace the minimum,
            # those equal to m extend its mask, and those above m leave it.
            left = (table[top],) * m + (table[top | mask],) + (table[mask],) * (3 - m)
            right = (table[1],) * m + (table[2 * mask + 1],) + (table[2 * mask],) * (3 - m)
            for a in left:
                for b in right:
                    jump = 1 + b - a
                    assert 0 <= jump <= w
                    counts[jump] += weight
    assert middles == 4**n
    assert sum(counts) == 4**(n + 2)
    assert sum(j * c for j, c in enumerate(counts)) == 4**(n + 2)
    return counts


def check_toy():
    # Select the leftmost largest binary 4-mer in each six-bit window.
    toy = bytes(max(range(3), key=lambda i: (x >> (2 - i)) & 15) for x in range(64))
    direct = [0] * 4
    for word in product("ACGT", repeat=7):
        a = toy[least_mask(word[:-1])]
        b = toy[least_mask(word[1:])]
        jump = 1 + b - a
        assert 0 <= jump <= 3
        direct[jump] += 1
    assert direct == dna_histogram(toy, 3, 4)


def check_dna_exact():
    counts = dna_histogram(TABLE, W, K)
    total = 4**L
    orbits, remainder = divmod(total - 4, L)
    assert remainder == 0
    charges = sum(counts[1:])
    assert charges == 4 + ((L + W - 1) // W) * orbits == 5052902704
    density = Fraction(charges, total)
    assert density == Fraction(315806419, 1073741824)
    return counts, density


# One unsigned byte per mask, in increasing mask order, compressed with XZ.
TABLE = lzma.decompress(base64.b85decode(
    b'{Wp48S^xk9=GL@E0stWa8~^|S5YJf5;Q#**S6u)A0O{dUOe-EJ?MyX4mwf}eRqvEQ;$a;fS!ypp-luN}E+E9>#Eg'
    b'^pS5+F@8ZJdJtN&T$4!Hmf6=+g{R~a;BuWRy*1O|H9^r;eR?idFpl!?A&5+{~URHgJEi^H6U6Wmq(c*>)Wu_Y#Tj'
    b'yD$i?`Qx^zVOvOtUwwjaMzwyo~^r1VwnoH01er{g<0%%%%t0d)~t$T*FT)!B{6xMROXC9qL52rGHGGq-#>_1$hp3'
    b'0vhs?*D>;Y|?^nXLd{-b`hb9yEsp?jotgOw__XG=8JTNmK+a0!PODF*y`3V-Tt>c?Av9VQ|<U788xlqlx&ZyP_!`'
    b'5LlluO!s09=L15U>-T>nrInA&=C&p%5+V|H%x^m40Z=`P(PC6=o@-f1<)wEvl-ZsXP;nm?b@PcUO<~booH3;e@h('
    b'=>wTu|HUT3tA@Xnr%ECGOZ+3Vlx`#=vz{eu{X<UB=i|<!aNh6lmH-NpJ`UZnJ3u$MBG4dn)o>;hg<ytbu=(fgFao'
    b'm85XFu_zOO9tq^oJ1n$x3ktl&4MHzPvY1zgK+TdG7I6_j@ZY;#z}&Y<CsM-YJQN)ZSAX56+$DigVUJ(SYc@A8tGN'
    b'13El4q$dYDC~jUhF`?D0Yd>)bU*SqcL)o85fpo&TVJWA>_Od?KK(49OIyhKE$QMhFRUHZ^S;X`g$>kWNma}@%#y_'
    b'qAzJo!RoSPr)uyrVnqcp#H-tC^>N9^%urm;2cu?huQ1eeE2CpcGlp~QBKxt~#V-a8Rd=a6UtKbj4_h1IRoY0@~UC'
    b'@M6#WHxuIO2)qz3xEeM;T<D0?T~59BDF+rum325P_E-K=Txcem-2gSsYc15%po}_b!1s?UuxVn@!5;K^l5QTb9C^'
    b'+Ab5yvOI5Vw^zT+D^o7hE$~)0g%)o<CZz4vxwEP|0cIH}t#yyZ5|7Dqizamu7m5oIni8F<kfyipel=qrX>#zUw(`'
    b'koz|NmnlEb05t5;CbWp&mxRp(#pc~9pKLWK|+^HSRM{@zSyx0P}$o{?v^7HC=ZziVmzHU&QNPdyvRWV$qog(<OXK'
    b'Fj6%##I+Q@g=q+d>BsI`5lh7Gpdu$I!x167{nS$M=iU%tOgYGR_Vn%#P)^PIn*a|#V=y?hKq?WbyA1XGo#(nv|qp'
    b'd%~qCjXQ+For1doTrtFT?<w^PuaBvLIm682m?7ISGU|%$u5-Pe#TULykixLXrP8(@hMwc(J`1F85r1`|VzgT$rDc'
    b'8}MM!|Kp9hB*!);0<6J|RX3zN>h2cDpvKHFg<j$AOxW?78O9lN~1@dOuf;oIwWFbZRDyTiI6Vv_2?Vs}!K+{tt5a'
    b'GkvIXpvU8z=X3U+#u6nD;5J6t|1-KC#ipsq#J=&_M-}`_Ij^3@Cv=~PY=Z<vYtPHm!{i~m#eu`(p7!mi!^;}12a0'
    b'`p7iIxrq$MJSb}2BTby!zjUV}S%FfP)J<rC}v!4xIMr6Qi>rbbI)ylmta`J0F#xd}bO{EF6ULrK@cJ1Y`2+U@8f7'
    b'KPYY$~SLBenTA(6`^THXiPR$G0r%>E+2=gTtYXB@4{jB+)@@23-En`*!HJ7vW8<eEno1THyPTvJ+8XIGF{q5iY>I'
    b'+Bio<k4_P?0a~A7no|+|eI24b|ziu*1zZA93qr^p+H$u8h&F?7jT8}-|$ZSANp>eC5UtZDmhi26Katu$hXFmZ%nQ'
    b'rbyB+V*^59~sgs6MbUSJZmf{D}jnTwF`|z6Co$>6(5KjV2$M1SmOki1-$e)Eg>5X_$o28h|t|28O>3)`_i3)K#qA'
    b'd4<eMoRci1pxVux&XS@Cu<8Og{54vqpyonTlVn{+sN2KBhAIe7?ufM^q8YNr8j1}3{sv=5v~@9Dt9RO$_<f_V@z^'
    b'^$1X;jjuZ3b%)D~nIKTB)XfX*qDQSA}Y(E>EVjE9;~t$cOd=i-Ywy>~`2W6@Q_XZSKIHdV9Gf+9tLD;6fy{Nfod2'
    b'%dim5iNct+(Ut#^&WHgj)Fkav+}>7?oQuT;u#xuzcm}kPB$m|A2UNmde$O-+TKe8K>{*<*UEgDu=0^rCC~P{jwA|'
    b'eeg-E6M~R-s+Lh_22o|yecDgQH1=%OYp}bSf+5u!Pu@cWM%<Uj#TG;*$I@T(pWY3bH&k3xXdtYo{kG~t;r@8$|p*'
    b'b1jIWQM#0#bfCW8)MMw$j~;NN&peR`QEVf~t?Zv*nP`Iwy`<k51DYCbUfI))-Y=ZwtT8Gks<$pMqV&#TZEJz5*yx'
    b'XkI_^!v`;CYn3+Kk`Y1K{m=fLn{X#gvB`hBf?%H==tW&?aq%8Vb{~T}$WlNgJ20lzHt2uO*4T4!^-i6_eZEZ~CBg'
    b'$%`OG^U-p0ZDt_Zw^&o`JR38g@3r}qAZ=QW*gs6TleFuBjsCe?@0l?Z9w{nf+zCjz;4><-9yK(!D)zVk>x_(TZg1'
    b'K@Q4YdunCD#V;+<FAmujyyv0IM4(Q4C0=|&%=5bDgR5*-$HLNhzqOP=uq$2)Jr>r*Cm-T*O1P`_HPXmW%Cg*w$KN'
    b'%D9i69@vTp4Bi&7@L`y?o97&qi$iUPx<!;n@>D{EFm6spsS?6RPYJ>a+rWM1`0@EW@B`u=~9eu4hzRIV4;&<#bg>'
    b'b(KkH|v2)axE8JOtJNM++wN0BA>a$+-JeT76{KHJLMc<0K$yH%=<1iYXz)G3fX?2&q!3&Etb8CeD_(Wy|fUEu5d5'
    b'Vg80LEMm>oPMtK2+PxV_H@n`0)T~Ma&}TaTX}AT}97wJ^6+3+I5DqOy(ZZHhqgpvG8aL*Xcn!|AIQ7@ERSeQp5Wa'
    b'Y0AHYJgydXjj1qq33>Jt?y$}jL-L$jqKF5aQVYRo(J@Fft4zLAm&2e!;&tjWy{#r`e{ZQJrwq6NqP&zmL~Tq@AD_'
    b'QBwZqI=#B8FS|0!@Qa+sp5S%mF**vrPznkRPfs;*iKI+5iP9xm@1`xEJ>WiexCw_T^bcDFpO&cF?6GErca-*ACEf'
    b'Tz`a?CH9Ea{kw68fo3dkU&hB1Ih$)1JCV8@)NHlQ#@`#`~U152LoqvLh0BkH&@roMO<dM-s^1ZO1#fZSX=TKnhvJ'
    b'#^bpw-YmPQoY7By-4BR^RTQ<zj}wQOu<OMFFP-6ro<;B~f~F&=0icG&mX#d`sE%gYVcK#1}3`+9zl#{nh3&XZn?{'
    b'6#|i*#lnH??`1TBmiNsWlTt~Yw4`5Lf*GrD-}`37PS3R>$a>?^GHjt~9CKMSm7R}7YLu7QUD3=fJ2aW2UK?lj@Q4'
    b'G{*I!RTy}ay&Qy8Qys#s&6DOfmgGHoE)slR}1ttO6UPC=)_^9)}y?(k<##dR!}3M7y=85W&|{}RL!cAys_>mh@Vs'
    b'Ij!Fmn6u?&k0EltF+=7<f$$;aVN+bM%b8e3^>QeX;srXR-bo9B3WTDZ}p3CPRLR~nq%s0Mk)3_pGTg_Cj)Q0iUm;'
    b'tefG>5p4nuGop~hQU>f;@n_6YFU;fDsBv+x=4&TR*cvM+!*AMFKo06Kx%MZkjxN~(sj*~9Jw=|<p>i#u1>ngmd-W'
    b'>@%FB|I3Sq^P48Vjr@JSsBVol3ccdP|m1t8j^DcKg9UzWF<HzqpQ6Z9Q+{LG0Rcqc327#E>XP;6rjZp1hZ|QEHYu'
    b'oCdxPQas8Z@hafIj&6&?D+AB6(b09I|6Y-&gOhyZ@<*5Pc?y+|yNuz?>NTjH#jt#i>8=3`li-^oh-C!G9(BLKgcX'
    b'{*b*V37ZthKKj7|WT<!M6JHwpAzRTJ<OOS>1L7v10YvLFWnN>j3J+(baN7^GwbiKWX>TZ|mTK+xwFrzT`NR2^sup'
    b'_M7iF4hy7FUpXHdKu*|CN7#kj7t=7P+I|>n0jFpz^xku?8^uY(Tu)yPT_D#{wZ6vONtTs7B7@F!_1t(RJ80%Xm&4'
    b'DLx<r32Gq+a0ivORN$^ptq&U#&OX8fnHc}PiNr&tcU#|!lZr?F2j&K%Tvy_O8zq}A&s{|rcupP_yDI&;2sSFy>uP'
    b')#*>XF~Gyv9IeC?S4f;yb_olaXeL?0XiJSSwlKF||{gwBWvf0NmUobkY+piF-11ZlgTK18-N0$s{={YDs_U`KMMu'
    b'QNu8=2Zdz^4-}(_bg1iadDgbk@O31;^a4g6L$0FIQf<$V<V?pc9l;*7LnY~d+yRjza2lCg+8J`L{539(J%>Zu2T3'
    b'Pzu)?k+4ymOWY4eJUKPWe%YwvG=L06UZh_YFyMUL`J7NCP=w8tDLhiJ15xkvqTBogKfX*0=ocD6no@X=|n6Xezc$'
    b'rAl1I2_gaWF*E+LLm@1dN^mv!<6eIw*YnWNCHp`2@9=7Sf3(q5-w0qxNl7yz`Asy|LCY~1dL?&XK)LrtI7db+L2O'
    b'mvz5L_IgBO+hNWGRkbxDNNa@j=X19;^;3^Xx%>vNUc(Hh(U19egtVMgUM4>Z^{Kr_2(&M%ry;7aPoAJkkCXTpKfF'
    b'nTNt6#k0KFy!S{#|<`WC@r+owbq;?V64=_U|r{SF#q28Fo^1SD;SUKnk@_oal@L<~9PcRCuX~AIqjF2)QpH1p4dy'
    b'J1H6OY?0DDA3I;6lAPsu;p;>lC3K^$i^LG!BQ&u<GUk>fw~1OU^j}=ps+<C%@UNMbs0?9)MP{WxRIivAW4z~{-Y('
    b'}yJF4RRR<Uk2m8aq}y@W(<HJA>&mTpPryqmIC|3{kK#($<XT^e3|0Nb+pxt6Xf+GK@nmesaH(vlIpB|EV7pmzc2c'
    b'u;CvlgKf7I*aSs8R28o^L|C;jbjRqWu^+GYYobYVD!8B8P@KtzGk44-e{9#_Cs=F0smIg=#l{48H!HmWmJUWKuxG'
    b'UY>#kI*pqVmj(^`rbZ%j62yLuD+TAOZ>wbeVO6~>TZtxP3CZSc`7wsCz&NUb6QIl?#V)sIrxZ!`XY`EUZ_0~@#U('
    b'-Q-yTDzzUiPYT?{p>*DKdViK}jYB-5<K=-`$K5Z6KndSa8(<ShU4XLN?R)n=Yz`&o1B?d(DuCP?(E~4U2Utig?kM'
    b'yH&Bb(=qQKG^KfWL9WIPJl+DLkQkiJxZ3-f|EwUlp$#yp&p$I)(+94o@RM{1)o_kQ-Q;%HL(k>w<PEt4Z@+sCSMi'
    b'JZwj2r*#N^1ekTjPcWB>pFtOm606r0uH00HwJfPe%5HvWU>vBYQl0ssI200dcD'
))


if __name__ == "__main__":
    check_toy()
    binary = check_binary()
    histogram, value = check_dna_exact()
    print(json.dumps({"w": W, "k": K, "binary_charges": binary,
                      "dna_jump_counts": histogram, "dna_charges": sum(histogram[1:])}))
    print(json.dumps({"interval": [str(value), str(value)]}))
