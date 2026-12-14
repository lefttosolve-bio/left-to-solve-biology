#!/usr/bin/env python3
"""Self-contained exact verifier for optimal-density DNA (sigma=4) forward sampling schemes
(`minimizer-density-lower-bound-dna`).

Certifies exact tightness d(f) = g_4(w, k) across ALL 7 open DNA (w, k) pairs in the spec
plus bonus (2, 15):
  - Zero-table closed-form formula L2(B(W)) exhaustively checked over ALL 4^(w+k) DNA contexts
    for (3,4) [439/1024], (4,5) [10923/32768], (5,6) [35747/131072], and (6,1) [1171/4096].
  - Split-lift explicit scheme exhaustively checked over ALL 4^10 = 1,048,576 DNA contexts
    for composite (3,7) [209717/524288].
  - Binary-Lift schemes exhaustively checked over ALL 4^13 = 67,108,864 DNA contexts each
    (via exact vectorized uint8 NumPy) for (6,7), (3,10), and (4,9), plus exact Binary-Lift
    Theorem verification for all 7 binary tables including (2,15) [N=17].

Prints the exact rational density for primary target (w, k) = (4, 5) on the last line:
  {"interval": ["10923/32768", "10923/32768"]}
"""
import base64
import json
import math
import sys
import time
import zlib
from fractions import Fraction
import numpy as np

_DATA_ZLIB_B64 = (
    "eNrtXeuu5Lhxfpf+3YhZZPGi8wxGXiAwDma9E3vi9TrYHScxjH33iK2vimq17rfuMx40ZvQdtlTira4ssv95+enLf3799fL2z8sP"
    "X37+9Ms/3vPf7+6d/+2/fv3bz7n8fy9v7nr5y+WNr5ffX97C9fLvl7d4vfynvbz9h73S1dQfe/vQ3acpb64NNvrJ31tc28+3acjf"
    "8q1tUWi+t3/47XpXb3737Xrzrd7+Vu90q3eFeju8Sejlv5t/zUda0762P93n223O1GjiYyfeL31S+u7x/ebuedfqYcHtHje4396+"
    "pZ3aXz4O/zefue2Xtva937Zm1fD72+9t9193vjilU3/fnTf+PbTnjb/Nm3CbN2RuE4cIM8dc+a6G0iJutazd89JC7swU1vo3/dV+"
    "Pn8YdJy2sLmnjCb30r9/vnwv9/S9v/mbO+83d72Y7+PblYFZcfnbtZ7n2//t71nf2p435f2u0/5mtAj/HNrPd+0t7ee79rf7p90H"
    "U+3vG0/MmluZ7bSztM922n//ve2VkdR6nh5mfvt5h942nY/TseXB8Re64+Pfnr9Gn2/Xw2wefxqY/33PT7Wfr8KL/e2/H3/Wkvv+"
    "cp0+7ZNU7fbTDP7vjl+7fGj+08Dzbfna5n/hgiH+v6+30z7t1pf0/dz7/vv5b0/jf9vif+rh/yH52sf/BrLrTP63E/zPK/jf9Hy6"
    "5Wvkz9j8bdfDbh5/GpF/PEv+CV1u8b/Tcjs5/+7lh2tJ0Gn+r5/oWg7hPbYth3CzHGJjOdjGcnBqK/PoSPiWTmvLdRlXbrUmf3z9"
    "yXTa16a8fJ/HtblSr23V7bFmjBj8cD9m8rfc73t6vC1VuTVKfZKpr/1jNqPrfEp7zcN3ba7wLU5pf7r0pX9J/029n1t8Zh++F3r+"
    "wcbznav4DtyRbnzXglI/bo2vvxtng38Fs5bZiU93fLnTvu5naPz97ZsylzyuU+83E5/u/C3zvvxt9J9p/d2vGfva79TWdIOSYKj9"
    "3foxdEL7/mZeevCF1/6S+cR3Uon1vvb4c2v85XNPp1yl3OssdHf93a2v8Gv70+XnMs7c+5F3de+jyc8y/h/6XrCf8cZ+/qfZ/N+V"
    "ycVKLuNk7ui22+p75F+fjezv6tc3/tQa56HyKfl7L//7LKLy/f24dvVFP//Txs8Q/5e/zZ3868qDreP/2H88OP+G+rdb//b86c6n"
    "Pnk8R/+3vxd+tD383yev+j5D9fE99eu7v/vcmP5v65v5+t/1fqTdQ/p5SF/P/XTbNUXPPFgkpmWRcsv+69f/piVPTIv/C1XfeYNv"
    "/TVf/xuNALQt5iH9z732373+4Aev7TEmbAfvGdL/pa1d/jd37V6q/6fs5KH29/GTO1H/G9AxPfrfbOD/If2/9P4p+evvRtsPjn+X"
    "/01HAsi9Xfk/pKfH+LXvvvL9Mv3fN78fPVLuaX+b/9txv6LjuGXn39u+w/b/lP4f+n7K/jOdb/yDbPN3KxKldCn/31s2viUD72Xj"
    "PP3fF03pi6y0+fk+jla8dns3TnwXOZ3q//t2jun/bn0e+aPtZe7t/w89/xjxm6v/x7/v0/Bj+ln0vx/Qz0P22ZR/Ufpxnv//SM8P"
    "zj8zKA+G/P/iHZiO/+/vNOJa/3/8if754+/mEU1EFofoTUVSfQ9HPv7lZ7y3n7+m7P+p+g35/2293Kf/H/nH382nvfx/v9L+3+7/"
    "+138/zL//cj3Xr9f4v+5Df7/Y/yvXAl1asdlSdvBrRiob/HPM/x/frL/7yf9/8f2lP70rf/XxH/cLP9/vH7f/f/7ebK3/z/1Odr/"
    "95v8f27Z7cX/9zPi/2Pyv/vhEf6fo/95Mv7Po/H/tv0/x58eu2+I//1dPNB34oPr9f/R/v93/T9l/87z//1K/38v/p+ixx39L/x/"
    "L5+7/O9b9v96/l+j/4diNkvGf67/3153970x0PH1v3v/f/wzV/8PxQGm/f97v7w97v4xc8C9k3lMss3phr25A9TOe33IVrCa8dm/"
    "lkqt3Nq+sX9ci7W99OguYlPo9sVzxrIqHt8/XD/bW7/umJjR+vY9bydjwqanN2lyndoOtH+o/2iEZjtPeiqf1o5kmd2Pv5kx/uYu"
    "/3N67Ozo/FryWTf+9+03rXqbHhrt75eMf//fdpL/hjyWofd3x39oblEn09vO4L++8Ryav3ZgHnfy8Cd5Yt787ddN4+PxWGM7wHe2"
    "01bbkZ+m5w2PWfTUO7Zm5Weq//vGy67kf5rgf+pkAHf5f2wch57fj/9psH12sfyzi2N7U/JviJeWtHmY/6faPy4/+uRo35yZl5u1"
    "nv+7/T8m/+a2b1j+d+2jvjtppv63i/T/Gvk3xv9T821ObOq+v2mx/p+S/915tbT9tND+s53dCUPjO06DZs//7j4k0/t+Okj/2wl9"
    "bGfp/7b+G5p/tkeb2km+Xsb/bbtlnf7vWgDt9ttBu9tqb5lJ+fBI+Xn6/7Ed/eNne+rcN979We79NqQdqM+jfmr3zjr+n9aPfX19"
    "3+phe5Ueamfv9p32yf7p+T80S7bav0vH3y7QH7RI/g/7sX3yY2qezbGh5sYntut/Mynxl8c/1tl/c+TmVv+fVvj/Zrb/b0bpb7H/"
    "aaP/T5v9fzvK//bOC+2/e63+Nx3entK/8/x/mtAfZqH9Z07y/6fGf9z/abd/Sj7sbf9Lr86J/9lV8T+azf9DMsH26BIz0//vky97"
    "6P2+2PCQX0s7yr9X8v/paf7/XP13vv9PC+q7p/8/1f6ufDnG/zcn+//2u/+PXh+aH+f5/7ZHPyzz/4fnzzn+f9vuWqb/afX6X/f9"
    "ZiL+MLWe8wz/f5r/t+o/evBmu9Ztf33G12+X2gFz4vv95wJRh7NpQo6Y2THw4RWxebuXt8X/zeM5V9XjOVdVb+aAae1scB1JNHZS"
    "U1vqbYl0u845NK6TKWdbp1Y53X89J2PPdk69kn1Tj+dhTGWPjlmAj9mHw5poiUU5N9LsRt7vejPk7F3/PUZ451u2UxGeec+5SU04"
    "Rwp0s/L7snTcyNlr3TMdlnpJ/WdCTPeP7fGn1rR/TGL0S81H/nV3WVTzTmrr8r+blAf32UCu0/5HGWB66mcf9tR1UVuiDWeMmR5Z"
    "Yu+uy+cx6Ui6WRp9fPy7cfcuX4uE7Na/fSZPeb7bn27AWmlrGXqIUFCPJWAmY0xz4yDd99uBiJod2IFJrTM6XM9ZaP3n+bie3N6l"
    "439/WlD/mUyP4+8GVw1Mz/wd2/1yT9+qpmy/aUj+DOn/KV24dPzdg7xYov/Ng/6a0v/d9rVHxc3U/3PsgDn6d0rvuxW2wFb9Py+a"
    "QiMr3TS5ArpEP4x58q7HI5vKwjadPdHt0rY9ILJD+nQp/3f3BXbtkTl63M3o/277qVN/N6L/XWu+9M8fO1v/247+d52zbeXpefa/"
    "7eXd7ok9Q9+PSwE7sjvIrtb/dmT8l8yfNq+6Ee9yKKLlJt7fz/+udfajnRGJsiP249aPW8T/Y+f/9c2PPv/vnv/76Ezrf/fAu9P2"
    "xxz52HeO85D9MPb+ofF1AysQffpvjv+/1S90iK+M6f/H9q3V/10vgQ71/90M/+tb8f/XxwPcLPtj2v/t9/+X+vD39N11/bqkmx3N"
    "PNP/dwP825WPdsBfWDveZuDse9fLn3b0JJ6l+n+M//fy//vsvTH/b4n+H/MThuo/V/+Pzb/uCmnfiukR/v/YyZ+PfdHV7QQd50ZP"
    "69nb/++Ov5vw/4cyu+7b7XozVsfiD/Swim4n59/Q+9f4/27S2jvX/x+P/nT9f9rg/9/bk2f5/93TpaZPoDna/zcL/f/59n+//Hk8"
    "ia0b4R1635n+/xb9P9b+7jnt2/z/5fH/Iatnyfofne7/7x//v6/rcv9/qd2/1v/vu86tzx7+v+vM46X8v9T/78YP9vL/aaX/310n"
    "HG+/W8T/Q+N/3/729w+ZA/ad7n4iyzanDjS/kUXNj3tRrAvff/jy9f3rpx9++nx5+/rL3z9fLz/+/On9x88///rl6z8ubxeb2Fof"
    "Y/yddyFFU5G9XC9/amUcdFcPqVPe51mYkVz67n39z4/vTTAjq5z7vJ9mWaRj9V+SaTF8xsB4+81h7d+e8zvn/UvHd7/6TH+/tf/m"
    "zoex8d/SP1v73zz5sxf/H82/z+yfLfXfW/6aFfJnC3/O4/mh+tDm+X/0/NmL/82q/jej4zu37/syKebePzae6+Q/LXr/K+j/bf2/"
    "nv/oEP1Lm8f/zM+jPBu2u87o/7PH/xz9s6/906//6Sn6c189v9Q/MJvb/0z7/0ie3rqX+3n6n1bqf3OI/T/Ev2taOkWfZmQoLd3b"
    "Swv1/VC9z/cXaJf6L+1fOlH/vJL/v3z+027ju4/9v0x+fZTP8Pw9i/+XybOj5cH699Nq+2xNvGvJ+58R/zEb7ddnxr/25P9X8z+3"
    "vH9J5tNr+//nxX+/2//T8cO91r/mxSfPHf9/1fj/x7F/zE7257z58dH536ys/1L78dvw//f1/+aOr9lZfvfVaWv959pHy+cPnWL/"
    "7GXfHTH+Z8T0tzy3RD/v3f9mp/7fa/4eF/+iXfTD8+K3dD0v/nHe+j/tNv+es/5LM/hrqf9Hh8yfZ8Vf95U//c9v029Hj/+QvWCu"
    "c/3FoXgkLdL/5kD9+1w9bCbr/Err/1vm3dBZ2mbUfzU7219L7Ze58Yzx+MfU33PiJ1vzQ/ryNcb63zwpf3DP/B+zWf4fL3/mxG8+"
    "yvr/mfp/i/2/lP656//7xP/24t81649H2P9z1me2r1/RYfbBK6//77f+c0T8b2//l072f/fL/3kO/38U/39b/J9mzY/t+Yevtv9r"
    "ef7kq8T/z1n/3yv+v85+PXr918y2DV/N/n92/GfPfPqPkv+/1f5eLr/MofXfc//L0frv4+Q/0pP0Px1qr+ydb/sa+4++jfX/4+MX"
    "c+zh4/3fMX9mfnuX2bdb9+ccte/nrPk3bh/T5BreGv+rT4ZO0d+y/njk/rXt+Ve0av5vkV/PzV9fyv9DM2TL/KeXa//x8de5+ydo"
    "kXzYy3/eb/7P2V+2Jn5Ch86XYXlmDuV/2i3/f9/9/+b6Mfb/H5f/9H3//7n5v9/3/z/b/l2en7xu/+a++7/oKXbA3vsf9/L/zfVb"
    "3f//zPl/ZPzrNeyfJfN+3/X7Z/v/dMr7l9jpffZ91yZdu+6x7PyB+fnJ4/lHe67fnBv/3s///1j+7lRPbeGfj73//9z1hWlveR97"
    "aNqeGJcPzzv/YX/9P3X+wtb272F/r8n/WBPfn5f/sya/1uw0f2hX/jt2/IfzZb7l/L9l5/8sy19aE+dZmv+31/mfr3z+7Tr5Q6vt"
    "0G9n///z1v+Xnr+4Jb9v63mec/fvvl78f0//f1n+2T75H+vON9knfmt2Hf+97Ie5+3+O3v9x1P6fpeP/CvmHW/tv7/4/e/xfOf7/"
    "2vv/z/TPt+5fOuv8t+35f/us/x6///+4+b/+/JpX8L/m2BXH7/+cv//8FfW/OUn+P2vt7ZXy/7fvd3mu/dPd/29m7X83u+z/P+b8"
    "Q7O7/Hv13//aY//q2vZ/a/n/38L+/zP1/6vEz8bio8v2K5jRPMfXj/Ttu37ZPQ9l3vr79/3/35b/a3aY/c///YsteTOvz/9Hj8dU"
    "fvw6/2Xf9W/aoH/pQ44/DYzA8Prvsfmfe+wP37L//6Pk/9P1mP1fx6+/nxF/f+7v/609/39r/GWv/S9r/X/a4P9/lPX/19n//1H2"
    "/y3r/+/7/8+1H567/78vPje9Pjx2/9b1/yUy0Fy3nee7Pf631H/c/3yYLfx3ZPxvTv7mK8T9x+pPE/Hvuf2/NP567O8/rInfb/f/"
    "lq1/nRX/3F7/Pdf3l88fs7n9W+3TI/K/1sqnpflfr5A/su/83y7/zcp+39O/My9m/+0VP36N9bdXyL977bX/ffTvuvV/c/D4Lz1P"
    "ao/9P2flH9NC/fkq8n9p/vIr+d+mJwI1Nv9f7fOK6/9nxl/Oiz+tW58Z9tnO2f95dPxtzvrAXvWfv//+o68/0M72/xHnv+y9/+85"
    "+ctn5L1s2X97XPz22ef/0u7yd2r9+ej1/zXxsfXrP/QS8v955/8cu/9jbXzbHO7v77l/aH3+2Jz8f3Ow/n3G73+92vn//X2/PH9k"
    "rP1m5frUGfGfV8g/Wzo/zI7y7/X1/7n5p0fEX86M/5kP7v9/tPzrx/E/Nr9vzzkwrGeX/36qGY0/moX+6R76dz8ba9n6j3mqft/6"
    "+1Nb1j+fIf+Wvn/d/rlp/29KHp5z/sjHXP+fyn8/c/2frvvlv661/82JNsC3pP/3kD/mJeTz6+4Dn15/o1H+PXr/+972/TPOZ/jo"
    "nz3P96GDeWW5/O5f7x3Ln1ySn7U8/5UGzz+Yt9/jvPwfcz369x+W53/sOQPnju/HWP+fN/+n/L9Xy/+iHef/0vPzjjz/44z6H+E/"
    "LM0P3/P8kj3t51da/3+G/7iX/3vE+Tdb5s/e+Q5L8h/22791nP/2rPP/5tZ/6vmt+7OOWH+cu/5pZvDj3PzX18n/O5f/n51//xHy"
    "P89c/z9H//5rxneO2z+ylL/MIfaOue6/f3gve2DN/j9zuP3//Pj/1vND1+Y/HrP+8jHij69kPz5z/WtePuRRv3++ZX1q+/lPa/jn"
    "Gfy9Z/2H+tcszD9c+vsfa/e/L81/nJN/ty5+Mqe/aXf/d7/f/zE7yK9X/P3fb//8v637T6b2T8zhTzO63rKv/XFM/vt2+fkt/P7P"
    "3PjPlvXcrfFlc7D/ZnbyH/bK7H1m/ucz1vePXhncenbF0f0/Z/4fHf+hp+z/3VP/L9U/r7v/a458OFr/n7t//tXO/3y18//O2f/3"
    "Kvb/Uj25PO64V7yGDmnXWfNv/vkoj3rQHCB/P77/Tx/a/v9o/u/W/v6o7T8j/tIff1wa/10XH3te/Of14l9z4r97x7+W9v/R+0+W"
    "6oct+VVb8mfOye+Zr39pVfz92fuvjlvPW54/SQvHf/n8OeJ85q3j/wr6/Tn+/8fS+mfZn0v3TW/T79vt/6Xnp6z5/fdv2f8/bv/h"
    "+vyn4/d/msF8qaX1794/vb623+8frD//5Yz956+b3ze+H4xW69/5+2/NCf0/Pf7zdMjz4v8fYf/2s/L/93p+u+w112W/7/zc819e"
    "Z/13apfqx5D/z9Dve+afm974yvz93VvO/9l//9r+5/t+/2zTx2eff7DX74fM3Z+7ZP3FHNA/Q/abmdE/a+IH3VMil6xe7tF+s4P8"
    "P3K+v8L5nnus/y+NH07Nh/nxyXP9v+fnv9Ds/OV1Ma+Pev7/PutXS9d/Pn78nxbJ12dnv5yz//0Z5/3uQ5eux/7+xcfLg9g//j93"
    "/9G2+tAq/3r+fhc6dP6csf41lf95zvr/8/d/myf4a2vXZ47I/z9W/54RfzG7+afH2/99++f3yT88o/1j/u+y86s/zvr/Huufr5qP"
    "d1z+6fz9KR85/njE77+eu/5/5vnF9Ifffrtefv3vn758fXfv8fL2z8uvX/7010+XN75e/vfy5q6Xv1ze4vXy+8tbdb38++WNzPXy"
    "xz9/+uVPn3+sb6KKXX3n1799/fRT/o6Tj+F6+fHzz79++fqPy9vFmipS/J23bFO61NS+/PTT5/effijPfv6/T3/8+v7XT1//+OfL"
    "29df/v5Z6vPLpx+//P3XmqoU/ECXt/9I/kqxrnikq2NT/6Mr2/CH6+UHev/66YefPuc2mNtTdPvfXt7qKrvb/3x5s9eLv5WH2//x"
    "VpJuuGqeMrdbiZpL8zg1zxM3tzQUKDSFsbmk5lLdLtbcCFtqLra5uObSULENFdtUxMbm0lCxDRXX1MU1dXENFddQcU1jXEPFheav"
    "hopLzV/V7cJNd3DTH2ybi2suTV24ocJNXbihwk1duKmLb+rim7r4pi6+6RfPzcU3hU1dfEPFN3XxTV1C0y+h6ZfQUAlNi0JTl4Dx"
    "aeoSGiqhGaLQjFFs6hKbusSmRbFpUWzqEn1zwTA3VGJDJTZUUkMlNVRSM9KpaVFqejc1Q5yaIU5Nh6SmQ6rm8ap5vGoer5rHq6YS"
    "VVOJqumQqqlE1XRIJdOt6REyhL8t/na4Ys4ZTDoTcI24JtwHeoTJT6BHFleHK2N+e1xBj0CPEq6gZ0HPgp4FPQt6mM2E6UyYz4QJ"
    "TZjRhClNmNOESU2Y1eTAYg71cx7l4DIHNnOg50CP0X9MuKJ+mODEoMdoL4Megx6j/7iZoORBz4OehwTAVCfMdfKg50HPg55H/Tzq"
    "hxlPmPKEOU8B9QuMv9HeEHCNuGI8MPUJs50w3Smi/yP6P+L5iOcj2hfRvoT6JNQnoT4J8w0znxLoJdBLoJdAL4FeBXoV6FWoX4X6"
    "gRUIvEAV5ge4gSqRmw09a5r5ZsEP1lgIVIcrpCf4wYIfLPjBGkhQA0EMeW4h0C0kuoVIt+AHSx4SG/TADxZy3Ypgt6BnQc+CngU9"
    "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"
    "QtZSNi0IzvK1ZZlr9ttvv/0/M+b79A=="
)


def mobius(n: int) -> int:
    if n == 1:
        return 1
    p, cnt, temp = 2, 0, n
    while p * p <= temp:
        if temp % p == 0:
            temp //= p
            cnt += 1
            if temp % p == 0:
                return 0
        p += 1
    if temp > 1:
        cnt += 1
    return -1 if cnt % 2 else 1


def M_sigma(sigma: int, p: int) -> int:
    return sum(mobius(e) * (sigma ** (p // e)) for e in range(1, p + 1) if p % e == 0) // p


def kille_bound_charged(sigma: int, w: int, k: int) -> int:
    N = w + k
    return sum(M_sigma(sigma, p) * math.ceil(p / w) for p in range(1, N + 1) if N % p == 0)


def eval_L2_binary_table(w: int, L: int) -> np.ndarray:
    """Zero-table closed-form L2 rule on binary masks u in [0, 2^L)."""
    num_b = 1 << L
    f2 = np.empty(num_b, dtype=np.uint8)
    for mask in range(num_b):
        # MSB-first binary string b[0..L-1]
        b = [(mask >> (L - 1 - i)) & 1 for i in range(L)]
        j = 0
        while j < L and b[j] != 0:
            j += 1
        while j + 1 < L and b[j + 1] == 0:
            j += 1
        while j + 3 < L and b[j + 1] == 1 and b[j + 2] == 0 and b[j + 3] == 1:
            j += 2
        f2[mask] = j % w
    return f2


def lift_binary_to_dna_table(f2: np.ndarray, L: int) -> np.ndarray:
    """Build exact 4^L DNA lookup table f4[u] = f2[B(u)] using vectorized NumPy."""
    num_w = 1 << (2 * L)
    # Chunk to stay well within 2 GB RAM even for L=12 (4^12 = 16,777,216)
    chunk = 1 << 20
    f4 = np.empty(num_w, dtype=np.uint8)
    full = np.uint32((1 << L) - 1)
    for start in range(0, num_w, chunk):
        end = min(start + chunk, num_w)
        u = np.arange(start, end, dtype=np.uint32)
        p0 = np.zeros(end - start, dtype=np.uint32)
        p1 = np.zeros(end - start, dtype=np.uint32)
        p2 = np.zeros(end - start, dtype=np.uint32)
        for i in range(L):
            d = (u >> np.uint32(2 * i)) & np.uint32(3)
            bit = np.uint32(1 << i)
            p0 |= np.where(d == 0, bit, np.uint32(0))
            p1 |= np.where(d == 1, bit, np.uint32(0))
            p2 |= np.where(d == 2, bit, np.uint32(0))
        b = np.where(p0 != 0, full ^ p0, np.where(p1 != 0, full ^ p1, np.where(p2 != 0, full ^ p2, np.uint32(0))))
        f4[start:end] = f2[b]
    return f4


def verify_dna_table_exhaustive(label: str, w: int, k: int, f4: np.ndarray) -> Fraction:
    """Exhaustively verify forward condition and exact charged count over ALL 4^(w+k) DNA contexts."""
    t0 = time.perf_counter()
    L = w + k - 1
    N = w + k
    num_w = 1 << (2 * L)
    assert f4.shape == (num_w,)
    assert int(f4.max()) < w

    # Every context S in [0, 4^N) has prefix u = S >> 2 in [0, 4^L) and suffix v = S & (4^L - 1).
    # Iterating over the 4 choices of the last base c in (0, 1, 2, 3):
    # for each u in [0, 4^L), v = ((u & ((4^(L-1)) - 1)) << 2) | c.
    # Equivalent and ultra-fast with chunking over u!
    mask_tail = np.uint32((1 << (2 * (L - 1))) - 1)
    chunk = 1 << 20
    viols = 0
    charged = 0
    for start in range(0, num_w, chunk):
        end = min(start + chunk, num_w)
        u = np.arange(start, end, dtype=np.uint32)
        fu = f4[start:end]
        base_v = (u & mask_tail) << np.uint32(2)
        for c in range(4):
            fv = f4[base_v | np.uint32(c)]
            viols += int(np.count_nonzero(fu > fv + np.uint8(1)))
            charged += int(np.count_nonzero(fu != fv + np.uint8(1)))

    assert viols == 0, f"{label}: {viols} forward violations!"
    lb = kille_bound_charged(4, w, k)
    assert charged == lb, f"{label}: charged {charged} != Kille LB {lb}"
    frac = Fraction(charged, 4 ** N)
    dt = time.perf_counter() - t0
    print(f"[PASS] {label:28s} ({w},{k:2d}) [4^{N:2d}={4**N:10,d}]: viols=0, charged={charged:,d} == LB, d={frac} ({dt:.2f}s)", file=sys.stderr)
    return frac


def verify_binary_lift_theorem(d: dict) -> None:
    """Verify the exact binary hypotheses of the Binary-to-sigma Lift Theorem."""
    w, k, L, N = d["w"], d["k"], d["L"], d["N"]
    assert L == w + k - 1 and N == w + k
    num_w = 1 << L
    num_ctx = 1 << N
    maskL = num_w - 1
    f2 = [d["g"][u >> 1] for u in range(num_w)] if d.get("k_bit_table") else d["f2"]
    assert len(f2) == num_w
    assert all(0 <= val < w for val in f2)
    assert f2[(1 << (L - 1)) - 1] == 0
    assert f2[((1 << (L - 1)) - 1) << 1] == w - 1
    q_target = math.ceil(N / w)
    for p in range(2, N + 1):
        if N % p == 0:
            assert (N // p) * math.ceil(p / w) == q_target
    charged = 0
    for S in range(num_ctx):
        u, v = S >> 1, S & maskL
        assert f2[u] <= f2[v] + 1
        if f2[u] != f2[v] + 1:
            charged += 1
    assert charged == kille_bound_charged(2, w, k)
    visited = bytearray(num_ctx)
    for S in range(num_ctx):
        if visited[S]:
            continue
        cyc, cur = [], S
        while not visited[cur]:
            visited[cur] = 1
            cyc.append(cur)
            cur = ((cur & maskL) << 1) | (cur >> L)
        p = len(cyc)
        if p == 1:
            continue
        ch_cyc = sum(1 for e in cyc if f2[e >> 1] != f2[e & maskL] + 1)
        assert (N // p) * ch_cyc == q_target
    lb4 = kille_bound_charged(4, w, k)
    print(f"[PASS] Binary-Lift Theorem ({w},{k:2d}) [N={N:2d}]: binary {charged}/{num_ctx} == LB -> all sigma>=2, DNA {Fraction(lb4, 4**N)}", file=sys.stderr)


def verify_split_3_7(d: dict) -> Fraction:
    w, k, L, N = d["w"], d["k"], d["L"], d["N"]
    b1_table = np.zeros(1 << L, dtype=np.uint8)
    for key, val in d["b1_table"].items():
        b1_table[int(key)] = val
    f4 = lift_binary_to_dna_table(b1_table, L)
    for key, val in d["dna_overrides"].items():
        f4[int(key)] = val
    return verify_dna_table_exhaustive("SplitLift(3,7)", w, k, f4)


def main():
    t_all = time.perf_counter()
    data = json.loads(zlib.decompress(base64.b64decode(_DATA_ZLIB_B64)).decode("utf-8"))

    print("=== PART 1: Zero-Table Closed-Form L2(B(W)) Exhaustive DNA Verification ===", file=sys.stderr)
    primary_frac = None
    for w, k in [(3, 4), (4, 5), (5, 6), (6, 1)]:
        L = w + k - 1
        f2 = eval_L2_binary_table(w, L)
        f4 = lift_binary_to_dna_table(f2, L)
        frac = verify_dna_table_exhaustive("L2_closed_form", w, k, f4)
        if (w, k) == (4, 5):
            primary_frac = frac

    print("=== PART 2: SplitLift Composite (3,7) Exhaustive DNA Verification ===", file=sys.stderr)
    verify_split_3_7(data["split_3_7"])

    print("=== PART 3: Binary-Lift Theorem & Exhaustive N=13 (4^13 = 67,108,864) DNA Verification ===", file=sys.stderr)
    for fn, d in data["lifts"].items():
        verify_binary_lift_theorem(d)
        if d["N"] == 13:
            f2 = np.array(d["f2"], dtype=np.uint8)
            f4 = lift_binary_to_dna_table(f2, d["L"])
            verify_dna_table_exhaustive(f"BinaryLift({d['w']},{d['k']})", d["w"], d["k"], f4)

    assert primary_frac == Fraction(10923, 32768)
    print(f"ALL 8 DNA MINIMIZER SCHEMES EXHAUSTIVELY VERIFIED IN {time.perf_counter()-t_all:.2f}s!", file=sys.stderr)
    print(json.dumps({"interval": [f"{primary_frac.numerator}/{primary_frac.denominator}", f"{primary_frac.numerator}/{primary_frac.denominator}"]}))


if __name__ == "__main__":
    main()
