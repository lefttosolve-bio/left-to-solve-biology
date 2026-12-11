"""Exact certificate for the four-letter forward-sampling problem at (3,7)."""

import base64
import json
import zlib
from fractions import Fraction

W, K, SIGMA = 3, 7, 4
# Base64 of a zlib stream. Each decoded, inflated byte is one window's offset.
PACKED = (
    "eNrt3YFyozoMhWHw+z/0btq0JYQkgJxgo4+Zzr3uVm1+0ME+NjJlHMdhcpT/xzj5etUeZ0f5/zu2tI+O"
    "H2bHhW+YfL1q3/39+fl80T46Hn9u/hI87v7+7Huv2kfH313/60n5vd4v2mPwfB4djz83P/3Lf/z0T//y"
    "H38+/jH5MQSPs/lf/Ln4q/f/G9tHxy/N/0TmP3u//+HPxU//8h8//dO//Mefj5//53/x8//6f/0ffuN/"
    "+pf/+Omf/uU/fv6f/+d/8fP/+n/9H37jf/qX//jpn/7lP/7z8UePsrHdXPysJuRlu/L5+nQ8/tz8Nfv/"
    "YWf89PfUqD+M1H/tmf85U/0b/lz8NfQ/3x9lr/5LJH7n55f/+Ok/pv8a8fp/+Y9f/X+P6/+R+Yej4/Hn"
    "5jf/H7z+CwmxpX10PP7c/PQv//HTP/3Lf/z5+Pl//hc//6//1//hN/6nf/mPn/7pX/7j5//5f/4XP/+v"
    "/9f/4Tf+p3/5j5/+6V/+48c/bPUbrcerf8efiP8d7/+d1wM/ax8dX33+R/0b/uT1/1v1G6nfj/59+Y+f"
    "/uP1+2H9B/t/+pf/+NX/W/+3/o1/Q9v8v/lf/Nb/6F/+46d/+pf/+NPw8//8L37+X/+v/8Nv/E//8h8/"
    "/dO//MfP//P//C9+/l//r//Db/xP//IfP/3Tv/zHj3/Y6jdaj1f/jj8Rfyv1v8NCLaH6P/Vv+NX/r3p/"
    "+M54+Y+f/uP1/9H4af1/dP8h1x8/fvX/1v+tf+N/0Tb/b/4Xv/U/+pf/+Omf/uU//jT8/D//i5//1//r"
    "//Ab/9O//MdP//Qv//Hz//w//4uf/9f/6//wG//Tv/zHT//0L//xn0D/C/V74+TrVXux/uaqs7KifXR8"
    "uXqi368a97/rdRmv5/dZ++h4/Mn5a/f/nek/Wj9Yq/7xyHj8efnpX/7jp3/6l//48Wdf/1+zXtrS/GXt"
    "+c+7n1+x/nwq/h3r7z3zm/+PPQ9xuvsf/lT89C//8dM//ct//PbPS+//Z9f0VTud/2/s83+Cv+XPz//r"
    "//V/+I3/6V/+46d/+pf/+B07r39n96+P+3/r/9b/9f/6P/zG//Qv//HTP/3Lf/yn4HdsOy45EN1/7ch4"
    "/Ln5q/b/gfqlvb8iOp6pcf/vuf4Lf27+Kvovt/sD7dV/hH90/fHjP0T/NeL1//If/zHx1v/r7b8e3T/+"
    "0/H4c/Ob/4/f/+fPz1y++7uf5M/9ebJh6rS9GD//KrPvT9rR+LfwT/fT/OH92WB21l73+efn868djc/O"
    "T//v0P/tDzxrr7t+5eEeZtH4z+T/5f+n+f/Xfvj55/rZev5Wxmfnp3/6p/+8/Pw//4uf/9f/V7z/b/g6"
    "Ov4j/d+Tdgr/3zA//fcw/n/cjsZ/bP4rMv/Z+/2vYX76p3/6z8vP//O/+Pl//T//z//z//Rv/G/8z//T"
    "P/3Tfz5+R676b/y5+av3/53F17j/q3/Dn7n+t0r9f5Bf/T9+/Mfov0Z8uP/feQ+Q//gz81v/t/6N3/q/"
    "+f+G1n8X68eW29H4j81/P2gvr58Ez9+G+Oz89N/q+l8w/sF+E/N2s8+/DCeq/22Yn/57WP/fEf/zs/If"
    "/4t4/p//xc//6/89/99m/7dx/mNDfHZ++vf8b3v5P//5WT4Pr+pf1sdn56d/+qf/vPz8P/+Ln//X//P/"
    "/D//T//G/8b//D/90z/95+N3bPdPEf94dDz+3Py16v9q1P+q/1P/hr+/+l/1//Iff179Vxk/2P9H/uM/"
    "JN76v/Vv/Nb/zf+r/38L/7WjVf+v/t/634b1v2rrh4/j+3j+ZQf/oP5X/X/H+l+5f8fz+v/Xf5/+c/Pz"
    "//wvfv5f/+/5f8//e/6f/j3/6/nfPPz0T//0n5ef/+d/8fP/+n/+n//n/+nf+N/4n/+nf/qn/wT6v8RP"
    "Hi8pk1q+cUV7sf5m6Rm2B+2j42+uzc7rf3d/uVyX69er9tHx+JPz1+7/O9N/tH7wbPVf+NX/0r/8x0//"
    "9C//8efit/6/ff33VPOf+FPxm/+Pz/+e6v6HPxU//ct//PRP//Iffz5+/v/++s/vj8/ap7v/zX9+5nFb"
    "+/zv559f/3Px6//1f/iN/+lf/uOnf/qX//j5/7T+//5+cWr/t8b/517/P/f8j/5f/4ff+J/+5T9++qd/"
    "+Y8/L79j+/5pkefHj47Hn5u/av8fqF/a+yui45ka9/+e67/w5+avov9yuz/QXv1H+EfXHz/+Q/RfI17/"
    "L//xHxNv/d/+9/jt/2/+v9b+vwvv751smDptL8aPS+/vnuzbO2lH49/Df/k916+x1v7Hl3+bnN9rOxqf"
    "nZ/+e9j/uzP9L/79jfzR87cyPjs//dM//efl5//5X/z8v/7f+//e9v6bMvtcFd9fFI3/DH+Z7UE9lFb4"
    "6d/7vz6S/xH+7u9/7fLTP/3Tf15+/p//xc//6//5/7f6/2Hj++tPNf6Z//12+Onf+N/4n/+nf/qnf/wO"
    "9e/48/BX7/87i69x/1f/hr9X/ir6LxXq/4P86v/x4z9G/zXiw/3/znuA/Mefmd/6v/Vv/Nb/zf+/cf73"
    "Sfvo+Cb5rx3z7ucHNsRn56f/Vtf/KsSP5Zj61xrrX9HztzI+Oz/997D+v/P6r4in/9z8/D//i5//1/97"
    "/r+p5/8j/nlDfHZ++vf8b5Pj33n9zNdsxk3761vr46f7n33FD2/b/+wt/NP9RH9+xxDhv/5O+qf/LvQ/"
    "if9rB/K/dK7/Ybv+788n/8//4uf/9f/8P//P/9O/8X+b49/5+P3F/ucr4/sd/3+3+X/65//35n/v839j"
    "qX3/c+Sq/8afm79W/V+N+l/1f+rf8H82vsr4v6j/l//4s+q/yvjB/j/yH/8h8db/rX/jt/5v/l/9fxP8"
    "145Z/b/6/9Trf9XWDx/HN7v+FT1/K+Oz89N/q/ovq/bveF7/L//xq//n//lf/Py/5/89/+/5f8//e/63"
    "x+d/o8+/L9bPDv3yf7uXDc9PL54/+qf/RM//l/n+Gbnqf9T/8//8L37+n//n//l/+jf+72X8q/6/8vif"
    "/6d/9f959D+P/70fDN83g/IDP6/ne9ZerL9ZeobtQfvo+JtrtfP6391fLuOy69er9tHx+JPz1+7/O9N/"
    "tH7wbPVf+HPx07/8x0//9C//8eNPv/4/OyXfb4m5zY+W5i+rz3/Of/6/K75t368/n4r/rn3u62/+Pz7/"
    "e7L7H/5E/PQv//HTP/3Lf/z5+Pn/++v/zO/l8/+3Hr+1z4+f/9f/6//wG//Tv/zHT//0L//xO3Zd/87u"
    "X5/wv6/q30/Fv6P+n//X/+v/8Bv/07/8x0//9C//8ffI79i+f1rEPx4djz83f9X+P1C/tPdXRMczNe7/"
    "Pdd/4c/NX0X/5XZ/oL36j/CPrj9+/Ifov0a8/l/+4z8m3vq//e/x2//f/H+t/X+/9w0p191ESinl7n2+"
    "vzvQrn1/93T/2r92NP49/D/vlgrsfzvO9yu+/Nvk/F7b0fjs/PTfw/7fnel/8e9v5I+ev5Xx2fnpn/7p"
    "Py8//8//4uf/9f/e//e599/Ve39RNL7Z9/99iJ/+vf+ryfdfner+1y4//dM//efl5//5X/z8v/6f/39j"
    "/zc8egdTjvHP/O//fU7+3/jf+N/4n/+nf/qn/6P5Herf8efhr97/dxZf4/6v/g1/r/xV9F8q1P8H+dX/"
    "48d/jP5rxIf7/533APmPPzO/9X/r3/it/5v/f+P875P20fFN8l875t3Pz2+Iz85P/62u/1WIH8sx9a81"
    "1r+i529lfHZ++u9h/X/n9V8RT/+5+fl//hc//6//9/z/+/q/HfXvEf+8IT47P/17/rfJ8e+8fuZrNmMo"
    "k/bXt9bHT/c/+/0MPfF/7yh7+/kj/Jf/0j/995L/k/gq+d+Z/hc//8b45fPH//O/+Pl//T//z//z//Rv"
    "/N/++PfF/ucr4/vhn75P5Gc+IMJfbn0V/dN/Lv/fu/6r3D8HR+r6b/y5+WvV/9Wo/1X/p/4N/2fjq4z/"
    "i/p/+Y8/q/6rjB/s/yP/8R8Sb/3f+jd+6//m/9X/N8F/7ZjV/6v/T73+V2398HF8s+tf0fO3Mj47P/23"
    "qv+yav+O5/X/8h+/+n/+n//Fz/97/t/z/57/9/y/5397fP53/vzrdzsan4f/2+3c1g/QP/2nev7/Lj7X"
    "8/9F/T//z//i5//5f/6f/6d/4/9Oxr/q/5f8+zb+hd9H//Sfx/8nr/+f76dayj+Qbv5A"
)


def make_table():
    table = zlib.decompress(base64.b64decode(PACKED, validate=True))
    if len(table) != SIGMA**(W + K - 1) or max(table) >= W:
        raise ValueError("invalid four-letter table")
    return table


def bound_count(n):
    # Primitive words of period p split into rotation classes of exactly p words.
    primitive = {}
    bound = 0
    for p in range(1, n + 1):
        if n % p:
            continue
        shorter = sum(count for d, count in primitive.items() if p % d == 0)
        primitive[p] = SIGMA**p - shorter
        necklaces, remainder = divmod(primitive[p], p)
        if remainder:
            raise ArithmeticError("nonintegral necklace count")
        bound += necklaces * ((p + W - 1) // W)
    return bound


def main():
    table = make_table()
    n = W + K
    windows = len(table)
    contexts = SIGMA**n
    charged = 0
    for word in range(contexts):
        # First-letter-most-significant base four, including leading A's.
        before = table[word // SIGMA]
        after = table[word % windows] + 1
        if before > after:
            raise ValueError(f"forward violation at context {word}")
        charged += before != after
    bound = bound_count(n)
    if charged != bound:
        raise ValueError(f"{charged} charged contexts, lower bound is {bound}")
    density = str(Fraction(charged, contexts))
    print(f"w={W} k={K} contexts={contexts} violations=0 charged={charged} bound={bound}")
    print(json.dumps({"interval": [density, density]}))


if __name__ == "__main__":
    main()
