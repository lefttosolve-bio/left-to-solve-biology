"""An exact forward rule for eleven consecutive DNA 1-mers."""

if not __debug__:
    raise SystemExit(1)

import base64
import json
import lzma
from fractions import Fraction

W, K, Q = 11, 1, 4
N = W + K
DNA = "ACGT"

# One byte per window in lexicographic order, XZ compressed and Base64 encoded.
TABLE = lzma.decompress(base64.b64decode(
    b"/Td6WFoAAATm1rRGAgAhARYAAAB0L+Wj///XKC9dAAAC1DAWHdGj3AkoQoQ3z3qQi0DUFNxD9937E3ndeuDAhwj8"
    b"OI6RSOZDDFWZ5rJWsd4ZBgDvISB//7skPclW3/GPUrfO/bxRIj06iUpdMCxnLZQZSFaOrzIv2UemSR+8BeQlr690"
    b"Wpc062XUW1latia84i+3lsmKQylKWwt/7Q1TChI54vyPhn5hc+cKOOhpKz5kWecr5ylXq8zOLvROgN9W5IHY+MZ1"
    b"7UL3XBiHKFRfS28GZXNnXr0Yk9Qcnpyr2JSgtaerxd/6sKaobRdadA6nu/G1G/EwlKcwumO1UZmnebac1NZGlfja"
    b"bqwJIlbz17dLW6SltdsaF6aVZpSkdextSoBNnTaABqls/7sdF1GDAjHdQBwVmrjaWLxCL/Pe8SjY+Lp8CgwezPND"
    b"/xqhV5hepuZjFfoVzgXfGqWIiFo8ZBbi57apUQmn+LnvPttXURr+aGj9/SYRWgznauyG80m6kvIh2NmkTM4LLRES"
    b"ITGqA6yB2Oeb5DffGnTadj/qNCN481AH9naqjQ8dqvcUmoSz30GHzizzV6hl25tpv4pfjjAOxwX+FTfzVrGfRHb5"
    b"g8bOsO+JobT7aXQ5866/0dIgwHS4+a7qOJYLRiluCH0e0eaNZ7XZ0AH9vEj/8pM3xzGlRAaH5VdEV/cgf70Fxgpu"
    b"V5suCqCOs4HLQl+JTBqS3Zd7ydODUOorjmfJGTe+bS9WZ71PqOpsC2Pa1prUpurnHCLjy8qtstvg0rvCuIEZUQSE"
    b"Wkk7OtVjmsTVjkpXWYkCWBCGvwPIakGPx4oej0ROdz5S/HEL3Fnz/ntBwxBwTU3h4p3GSg5duJ8Bj1p9O+1tJZSv"
    b"W7oXosrVHW7WODkbXwHGaDeSBumo3jpN7hfia99bkqwCvLT7k4h4j1ZdEpeZPj5F3auf9lJcZk+6lzw45Rc84Kip"
    b"aVhBKb/oFpbLucuR5O4Atn0jKtaGHqLa+09Q32jj5GQV+oY2C+f0ANkU3H0/U/I9+T/msesBLazsuRXW9ngQ10r1"
    b"v69/SAP9odOhgZug+K+uMsDH0Viu1ZYpkUl94piEaX+OXKKcaKkl6XKIWjlkoLGacCf1OURPK+HyJ2MkYpFYgwJ3"
    b"GmEk+j1qmvxdObA8ScLdv/zakHAqnFwjLGXP09dT/k0smK6O+VsAf08TxG88cBxDc4xN98Bi0hLbkC1xlkD7nQGI"
    b"00/PqJBDAmiyVzm48BkgZtZXDpSuaOthcrkFRK220wRPv2H/MeGYRYuPrp8Xdv0/JGj9sIzdby2kq8RZ77VsV5Bu"
    b"zKTS2CurAvx3hsjZyb0ESUcjDTCMZClWgjwfjBGSegPss07m5Q0YG8eiR2id5j+I4vKMyqSH7jZqdlo1P1a1wrTL"
    b"t84RHX3uvYdCQMRt3l8DCPBURTsqXJJfeVfz5vToohBtgAJWyiFHKRS8/wfd5uEbkKfyRhw1S/6nu54On8KJJjUo"
    b"yZNoLMjA3a/2A+WSLjTaBo0SbXC8oSHeYB9f0+vDtOUNiAV5DTmQnZBwUoW+hBbJuVMqEaHgtnvIl8mRe0fzghFJ"
    b"mYph3wR8WEa6vCeFsiLkAyAFHmr9ykX/XF/E26zq0JcsiKAJVjT3IaoW5ESdSBr3i5Q2dGZjO0ZPKeNLCJKqk0S3"
    b"R4FFJbpObZ76FtZjgVzu8KYXU7h2PO3I8lfR4dBwzrpk0z5Z9w8C6gmvibzzpiglixy/63P+pgQa/HZ9li6oRSz1"
    b"euO7aCWaLm3eIbOOua61K1lnQaiEIKMHN/itbqPTvGliWCdgEXBmfrAiRCl9lhk33joRKqCIBZIGzxWV7w/art7p"
    b"W8IWcl7E8n0xJT8uLAMLQYHYsqo4mmQx8U7YIWxyN5E1TjolA95k/rsougVjUAqG2wqSztWlF4t8QnV7c1ykImH0"
    b"b3K5Bg/LhkwwwzH7lmx/kbGbo2hGELlkDOs8VPJ0Kgx8fzYwGQWlRJKtuJ+hrQw7rYHqMaXovS2CYAo1xpY2VDk3"
    b"lYH0oxYv1Wd/GxbQsCoi5h6dYwgjVF37uhkBdZpLDosg+pMMh0J0IOdb8WAuPlOuhmmj4E7YlAVRKxbihnZZzabG"
    b"03mK8k2xdKWlVoj5y+s/Gp5qSINyxwemElvVX1PtACZuI5zK45IXr9+Ay2JhzIVrx1fPoBQO7xbrN8qoeAAYNcW0"
    b"qAIOqBgoXGjaKD9YekMAtx1fv56RUw8IOhJ60Z3cR0U3Ctdj3zCXfN/ug+HAz3yVbC9qLiWpAVcmzwUJB181KloE"
    b"CfElcVLbLK7px6HSf70Y8AkF6ubhBfdHRpGd5A88S+pyGInD+MVkHAYAyZxcNB4QTF1Xj8WOojjo4qKFJYSXFvC+"
    b"7v/22P0QA7lWQrsmdCrmtd2JTR5iL8FooJCA9M/zcFMAlmVY1ur4545Auh4UkhDr4ecPWJwd2c4p1yZ0rAjXXdtx"
    b"TuRTxO6GU29oEllrgsOwXunxjNk0wrqOXfIAC20zWzx6bwOEc8dq157YAOhO/beL1Bmte0Krk37hNVLqgODvU8Nb"
    b"dEwOGJmaaulGmMF6TxVHRHmNcyvnWsuJs4Qtd9U1c89ECEZJHLq6ZKgFeTaHFSwHgMBXoR3hXPas/rPt/k0JLWHW"
    b"qllLubZMGzGAzbIq0qgGIVSx031rv/gnFuRxZBkrrRwqBE6h2kfhnZHsj5nbQ/vtY+aBn9hkk/jeT/ew1jLHJ7vJ"
    b"zF2DhiDvOyCWOTODAPDHL3t1V38Yu6GhJG4oiFkhx2VT368np7VfnlrJArvTy8SyToaRdw/uIMIvFnYg3SvmnZlp"
    b"tMqR0VL5FJszGCSlHoFkwu3GiiPeRCMl5Cr0SWa7ifZiHJai2FX6ocmJqwVqpNmUPGzNFZxz5Y3WS40A+3o4Lo7J"
    b"x6ggn1GWpSvBUbaRxVE+pPiWCq0zxkPcA/T6xMMi6EMEyWqE/2SUGID7HspLjJbn2MaDdqjwlcif3k5MCpevDuJv"
    b"VuRAEbaIpS0z4UejtRyIfgjHjxqqE0oqLSpS5iKFyQaoZfDKez1XSGc8MDVj+q2fL7aMAavd7PuY1Ck9XWZWPoV1"
    b"wRoBU7yo7rciM0VFV2gg1itPPS3MJ1TxrQUV9Wv9qCQreZy3B4srfpKXMH0YsiTj/KVnyKVcn1a6yXSox7kQbLfo"
    b"ZMO+gfWM7JEcenfC2IqOIrDsP5XS8M1ANazkZtML9HLfwHtgEsHJI1Ey3/sYpFLvY4slXIVvCUOsJd3ZDiKGWCwa"
    b"a7DGG9yhqqg3NYyHSQP/Z2QtgTrfNLn6iJpd4Qk9MuwrAeEUqH14iLwzeuYwNQTGMmcffCLC0/IuBOtcuujF3Gcr"
    b"3VeLv6xqbGD4pM61ZA2Z1dQyJLv0jq0MYSLy/waYRCbX2q9aa6MjpAVjNjDC8d6J7WlTah2YBUi630AEAuIXF5rV"
    b"mcoajidRfCdMIxEqkUZXbweXivUszLYOv7qXjICHjwc5lLeOKTvxEnlbn/l0RvdFec9OmbKkUpmS+aUbTYAKWtcu"
    b"oCAsqmTqsukzG4IgAbY8g1BoOEEG9cHbehqPJdGRGSju5tQKXezn0Ijgw167g0lZYwnBnyyu29cTQsBeaHSmFOzO"
    b"MmO5lgUA0IYEmmRB0PLQByXgVZ3A7iw3UmSG/helQFbJ8GbCOD3NospNGmZsi1HPhpb3SDQevs5pHpGaG3YMu9J+"
    b"ot31qFEAwB5dFwyzG9310aCktpLr4RWRXsrX3KKqvEJNC+TlXHWV0pzBzhd9WjpYJ9jnlLGQQNIRW82wqayYhhIv"
    b"C2vziC+lreXQIMw3KOe9MgDjo0XbOzqudLlgquVwI6aE52EMU/lnlfYJHeHG9rUFXQCSPO2FO8GRSZwTdKd05Si+"
    b"uuJc4k76hoCaI6tzqTAEMlQX+Pw86zAI/JobmEjtrDrPiKKvp/uJQZZ86/ls76GVBhsIfiDeDwElj7n6Er5oOTU9"
    b"gaXI/vtNLoV66FX4a2Cc2tZhGWgc0pCHLUgLpxQPyp4eiTBxaXc/aBPSVeszWBnQP3U60PT5SJ2N3d9eqT/1F/5h"
    b"4UiSqkDsfj1TZvBQNKRKyq514/cLW6cDwdmJcJ3VHk3ewahgwDyBZWs5Yghkz68dI45A7qCfiM3FFHwYn+t/ZatO"
    b"3DDUZlKKoBiQaTs2ToRE5pUS69SKYeI/kaiGJyY44pH/Q+BNT+eHExZI/DtgppgHGF945MDwZSEP5Zn3cNyNv9VB"
    b"EvjDv5htQD4AYBnjW2PQMVNntPRaO0npBWVFi76aA4/Ch8GoiKI3YfS1BXDoW+ljd9tzd6fEJiWkjceHggk7PmEL"
    b"TpnUjlt0z2WwRY/MnF+eG/dR6dlQYQ9sIsEwAAhBEV6Fmpyv+pv+fDrLkTUPS22Jlma9sRW++KRqQFMLwEaIw3NM"
    b"w8CNYGX7g0MlkGxjKXC//vJdIePZey72NNPOmvcQHV02OWdIx89PUK8IaXvRj0evJoWmP8KA3Z/ZCuuJu/2MSq/u"
    b"O+wdUYc2TOwbTN6QAfOt820UsaCfPfce8DuuFguMLeNubwDiIsvUbD7VPStD89rM/Rh+mMN2Txvd1RLW2DfmxK2g"
    b"jnG4yEb575fruT9Q2YqrbNWAMi1dG7p1kCdYtqTCd1SyxmRVs65kpomCrZyfBqOZZKngvGLEotRM0VZslkQ/rwq4"
    b"n4icpc2WLGvMmZPQ119xHSUpg10flPGOseLvD6VOlq8JjlTEYZwKyw23bK3V5cpS6F+2gGYxEeMjDqRe1xR9fWYj"
    b"DmI351ru9E8mpAqJtsDDqVAwWOS6hA8LAFssHclZ/kr1l0FGuE+MuwY6Tm9t+7RF3nf/UW/dWpmy6ULzoxJi4jQU"
    b"6j7BQb1FMGWOMrLZr11repgwSlBfovSZ0JE8QOLjHolPQLZ/fzsIobKWjSW0edLEopQJPcXmhuWb4ggfDTnFc38R"
    b"Jd11T3Qni/fMe89wFfwhyzq+z8A77ZX8laKIQl3x59N1Lkh5mSTu+GEP9xmaPzHq43GQTpefDgyTpzrr+72t6Ebr"
    b"oZc0npGpk9SNxKqj7+Kt3uBUxfhDYWXsJVopaQqbEuCLTma8UWCUNTDljA9VB1yij+C5OhOiTFIDlMZoEnfUv2gy"
    b"Q0ZQSF75yIYez0w7LNk/kAtTT4tL2kOi0yonvehMUVWIj91nmVcSlUAriS/4auJt8gSmwMG4hT5UcEHKxZkhygZX"
    b"o9MOSKuUe6OP46MTkK3vrQMuVI9en7aTfzYRAPHOOASCpIODliEL6Z4WvQdbngNaQ8GYJJoU/nwIkPyYbjmiV/QD"
    b"ZqmSn/9ER0JRak13wdkhzh84EKbRnBHUEe47pmfABFiWbHociFg+bpejY24znWnkiLbrj2aWMR7//fVQXDDCBxoi"
    b"no7LxjeQjGFJerlirkAqCAYP03av225ttiRAxRwzMk0XBu5oKtiiFy2xuqfeO2ZnxDvz/nFvAJDnQLzH+Lylknk2"
    b"hYYWKZ3DDzJOVuelfzABXixQciNU09K4VnUciMNi651HIYSxEBoaTnWR/4Pq2Dx39z1U2USTuvbSg0CIDsKaGCb4"
    b"QyItyOj2fkIYY++hYWl4M7oqiZbp+okhR1ql+2RkDGCfUcYSdeS3L4bhKPv/E+tpVSVlWammLa1HiBCfeGLAg4rN"
    b"qjAd9DJCi2XPF+1ca4hga3+DiMexlPJOAPyZ0/1mtZbC52G7iJYOyJtjyf0Fi67pmpkrhCqTJOaGUJHP6NZNga12"
    b"xcq6u6Su9a/9in4buxj0FvyjoHXe2xzo8KkeluEpereCWGguliOKPXyIK/mcH/LypND33vqc1RJsG5fyD5mdAwHJ"
    b"VYtwLzfzgEqfjEHOfVn0ErCZEJjBYumi89C9fjRnuX/UWxRfuYQCJRqlTwMyiLYBH/CC1Wrqw0ivw0W+6CTI0H0v"
    b"ubBKuGlHhe6msY91lXggJaIefNBbCvhk8B/X7vkeJCazi2/W7P+DQotT3au/oLeS6vYHui3OfoBX7zYVtgZTBfjy"
    b"Lph26+9M6C1bQLR5pRL1A+ohJCiL5qSrbvjI0UItddg8z0pQnT4p3qZ64OkldShWM1hXAPWJLkH7LakqeXBoeCCc"
    b"6YZsWUsg8O68mYc960DNlHFtFq0UQEtKvlpyMk50JRyxEi41qzGly7rETtah1+lpEkz3knXlyJDdp4+biIuYIgba"
    b"4/xNZm0Ir197vT9uOnrq79PIPg47JDlW2DvWtLXru7CkRVzPbunhsvD+1jtDHVR5l25nRgv823t32TN3R1PGDSeD"
    b"5eeo8gNkc3I9InkA/FTRufWxqTJ8QvwsDYjeCMfGiHnPZjfkrCRZ2zTfRaGN2Xr+mYqCEuvHCfobXDo6FmTERegU"
    b"JJqe4F091aU7MUpgDaIdOrsBhYm/nnKOfYnzRIXreuRGvIQVtP5l73G+W7b8apyPWaMXrk7Pmfcb0G8CzwpmSQQO"
    b"gdcwMBJ53e3a4tcPww5Mh4HTL319PQhhDqQVuOiU0AovsJluFNI+St0T6UsehxYNJsjFsMXN0t2YvCFDvdWz5t8e"
    b"u7B9fdiabwhAmalcYoMdb4/IMBsdLrAsMzayaFFRwEsi+jL3VGxm1bm/Af2yNXSnVZcmeksY20PnDdCueyEgwpKU"
    b"XP8dG0Vdj0wKC3O+/9T93QxsD3JombPG1tssZpHRvLimyMjagedTNLyboK1G8K+iTQZ7ISLbdH/haDEw0dQ7onj/"
    b"z+4Afcc8I9VIZ/AtyIpQAXAbmO5dLBtQw0qPhi7zIwzXxgI8kxndstX0koTRaZPmxbvka8hYRstSv6sZJTWF+eNx"
    b"oGe+eNdvgUYY1fLrCvrZfBuuOk1Ewi8TCAjaCXQU+tFFn9WydMleTMtMbsENdPM79HMU3QYNhobanOHBsnOyGmEy"
    b"4eirzDYPVbKUQ7f5p39jsTrDQhDl2roA7KQFKH3AgYMJCK7k77+NvHXXIa0JpDGL++FW4RSWvra2pzQckET64hoc"
    b"ukmrzbshDfon1HmiBj00fL38EPZj3bvhPCeulHDBuAG24S+/HSsc0Q5+J8qb8WPB3/lhg6Kue18vDy85ygKTTXcy"
    b"cxU/P7Z7+Gl1Hg+byA78l8JC9gn4vdX8eb4cHsGwoaCGGkyobblgHYX8yZ+IMN5VHJ/9vZc6Zxigpo9KkMmw/SQ1"
    b"Z3EEGnEY6oDiT1u8AuS6FL7hl89LeQBL/mzrIAREcUn/7Ykg7kC8o4JkKvQRN9Exq5Ph+EcWWNnVCqnK+EXnncua"
    b"cFyK/afuin0yDGu2KBXEJk3nE0Bp6jMdEQdNlAnn+wClo/U+w4QuX6nw1wHk44w7x5GUz9TVJWnw6E2XMYPHSc7E"
    b"YXn2klMMrIH7fOSM+++HzC9j+C3UDfcQMILLhut2UotzgDViCQYQQyenvXPd4lYkPuc+pWnvY7Fanpu2ckcA64zL"
    b"mYvpaMxwEbG8IRC6RGqtFTDzAGkIqiv7AuhyYWKgp/HWoDiMDApCateI3u2/qIYoN+rs0sqo/rgSlV0c9f1IQC/h"
    b"MmAdvH9fGn/Q+kkT04vA/TstOM+HFAuHb/OOIonv7RN1v5A/+G96NtAwEC3+woMZ1YWj2Lv3OH9J5KhYS2JxUOpQ"
    b"2W4ZfyofN7+Gz2IagHsvKx8wF4+oalHNQ+hrOx9D8vzOI33GlFA8CVwDrk/nwz1W1OKooFf7nwKIkIULdKJXMzb0"
    b"R8PRT5zhxXldFVOaMdr0mk6C/iezIWMIKc9t3w2if4hO2oTEbIV2sTa9uvbw7jKKKh2fGbnnpEIEIAUzwNAmIdz5"
    b"DkEu5wIb36SZ0SqDVpmnk39rNzYs5NPdhZeoUpQBR9VRTyiGBuTetSmz0CWRXOfmYmKmrzAaFDETct0Iid4E/JDS"
    b"14xXbqQ6vt8wJKUJYrSHp62tkeGgzLXRcaT1fz7oyeHsqqpDEEz4upW1Tid4IaK04Eqt/nnu/Zoia90C2mGpn8D8"
    b"pOdTuTH4oLwmmOz8y/9crVtn/61VnjXbSgTbRg6JlwQlNW0yOFhysmzZKiEOgZA9Rdu26EEQD3+DkodtNLX6cO6v"
    b"w3msDaNitH7SXAssGw68/xudcetu0GyueI+YoLF2Q2pBQaS40TweB6dhDsCtn+B2mocMOtsiaV4SPKI7aHAD7XP8"
    b"1IMOMp48Z2ZKhU69pVCyiXh/sS9uVGiq3jYN9eubocvynsNYdK1g/9LebetG3CqxXL+JW1/FcHmEX44QOjgaTKga"
    b"sdU/KvAXBZRnvWti/hP2WdvpzZYBjUQLaWvvj/72wDO1l9nYgTNL/GzvQNRNX9O64XrUQteiCK8EM0iVetEo6HGl"
    b"XtwyoLN76AyQS4doMJaDu6RqHhJlpf7HUaMVe1ATZjoR5krgiN6+2vs7wA0oRkbeHVdtgz5PYeltY4W71ritN1dS"
    b"cHD7irCWQUf4yowCa4PC4x4pRf1c1UwkmaGTosrlYBl+CRy/tdpVhlPhxfzP2lj3JCs4xC4WyUnPD4cikhCH9afP"
    b"3Rvh4M6+RID85YNjXv1E2OMh2ONFcGPsOpT5d2pY0TtpyvfdQEggfTbER82efEnrPFP2oZM8l41rfMagUuLZOOom"
    b"PAqDEYximcmfR/MfDIU639hnh+0LRhY0LjIzLGAE7gAALTPe7iflykG1K9Dzb60/b7J2X/5hUw0kdJPjbpvtx8l0"
    b"JMmR9iFwUr+suBaCZxRhtu6AURr5yrwjYEijTR/K45fsInPsmZUnOTNCHK7hfnTjpmfFdrzrNegD+KpbFKHnb7XT"
    b"2NuXi24JGALrh4pObJtUOvilalGDJCbCYSueHF8znARA17MXQtSB2zqSjREeXrIuOxuzxoWVw+/NrNrblk2thoG5"
    b"7IoBUIlq2iaLujuyHhhfQJqtQA10BDMvR63LiMchyMe9fGPZ3N/f2t6oA4IoHrBlNAVnexPqbSj+DyB0851xOL05"
    b"7phdLR1tYGosW275Orb1OxcCACMlpX6gNZzI7Zu5sWBZ4VfGv2OXV+HxecPfRLuwJ3D7lNmD90grp8b9XHCajbao"
    b"qv2OBqg4g/v8t9YfV2P3Zj/0RVrsMN0YXkoDQ5YXqEVI2KfQxzeOSd77gkJyEra50BChBPcbkH89R5HeBoc2KOE7"
    b"Uwxzc9k0hbBWW4Vq3LKK89ErojCbTghvx2yxHhF/aa097gDAIFecfha621kawAHmG3Sk6WRz6BgzkTgIQJvY1H6p"
    b"dGcV7pEb7ErxfaA9mOAuxA1vgEJMMv7JMJvhudQ8k4cbPUNLu1z7FLu35Eesb8yA4moYTUUbf2kgUEF9zxUfKEzN"
    b"D01hemaoO62zl5hGMVNlS6GVibzPUytqbmFFUosgSGmjjoRlgqS76C9HS87meQ0iOYow+ivGK5OVI6dd6NNbmwvQ"
    b"PXKlMUaMilL4GLWPKn4PDXujUHEDkT2x9iys2pceWk1ooAeIkDAQefZjzmVwhqo2A5sFZf/mwoJ3YdY4KrNcxk6F"
    b"gE6R1NU3vbzHX8vtxok/IyOer0XNVBbJpkqk5uBwkgTDVeIZwLAcNt6DDvESwmps/BwMxIQljpPpLmzxXQY7LcQN"
    b"ltj6ZgQDN6zwe/TTWsIsp9qASmYb/FP1TYZc19M/CpgdjOplmegLnxAuCR6u9xq3L6psNzoycPky5m/M/uhp2Z+l"
    b"UOmqD2xh/bAG3s81yyC7vnxdEn+dykBLrbMcNq2/pil2LClWxMwoQ6x1Ep9dASkziQgsc36XAjqUthx9+cLpU3QT"
    b"i8ilybJbFQtUJZbyyLds9jSXw+s9KX9Jp95ZZk9yIOctpIjZAJaSFg+GBW71NkJU7fFYdItR7aJFXFLwSxYIHtMq"
    b"WbR1t/GN5oaQYjA/wlHPpmwJDfjdEQa5KZMS8mbtPaLnKi2sdDFTO3s076K1gSZEKb4G8t+hFy7J75/xjuVMLseo"
    b"JotCuREV/+HOaj6fjDTz8IWujyYJfkXMf0MwuobFhPKMJzadQ2Oz0OOPxU80roKsQNxAy2VR0xzQSuv8YVDI/Lab"
    b"Im83D/DVVZMOK4NkbrcbtFl7fnihS8iF/gpnrjMqCHHAnsqeqYljuGy9dCsYgOmem3M15/GAc7EhunsjM+K+vSsn"
    b"wotixkP+VcghJqUT+6xm+ZmCiWocE2j/+j+uKAWOC5oragI9OMI6QcyVMsYlf4PnZLxtA55xW17NIH/31dyoFFNF"
    b"L7Y5Bf/fA1qnsgHFQX+dqUWr/nzAtAr5cHu7RE9rUqgER8YY6GNXSoE9Uv44L4SqDXfUtTPGZO1t34zDVTQh9T7e"
    b"DYcnx9etERz2l2JBSnhF+ysmbvL7aARvMoesWxS5QBiwV9AOO7CZo+Bz338KDiwIu13CdfoQ/KQ1H9xwD4zecDpP"
    b"7IPky0yLEzxmen0O4hbNZeVTvj4CctMWu6FueNlgGDsseiyjPJdb0iTCYi2SG/1QpE58oko7L4oQYQSXCMulhkx3"
    b"AzVIKbQH96sfgJTY49U2GKOxTLo/NM/gfvuQHyp2VVJvWh0qIYCSwCYyQMEbUqLn8kw2Ecg2luiJyNcpp7zIMzDR"
    b"6dsGMEcOCWbBGpi1csGjGElFt33X1pc1T++OP7gnDLrb4hDYNtm+ZxItA/Iq3Zzi2Y3LpQmE/x/I8pZPIP8KnI1i"
    b"t3cnuJ67N2MBuJAqeS8DWZ2sR5yZw8dfOr5r2GpG5wYNDSzMMYF09vXJTGPH4c+Q+vubf2Ml2bdYyNNoo/IkAQV4"
    b"qaa0iZW/WSyoOzHcnSI+DWyyiG3MGhvcsV8q6VIUU/gx4ieI13B0LAkAEWni8/U0KErt2zAeK1gkLNUAVbaB8Mz0"
    b"lLSFyB/51Gw1h7bUmrr+rafOl+p3aK0WZnTwoMZYXd5el711quXs2mRzqj4Saw0qiiorhA49A3HXrXncziBXlGXk"
    b"2Vx81wyJEPPrgG+Zme6whbWLwpbOYSHi4/UnWeVctQlXPrxdyPBou7lsbmX7lNPN94Dmga67/LK5vc8tgMQBeCti"
    b"ledoZFphq0f/pr6zXRmJ7W/DerMl+v3/mOG4R+5Q8YcSugVJ+5T1Tgxb32QTzoMgVu3tiWdFWtgP+C38J8kAEhyd"
    b"ZYCIE1fp4qpLGKmGFdqj7VDw2psio2FZ7ZkjGO7e95Ug53rSPHWEjxXRD6vnIRWhjolT8FFx3uHMy/d5eTeMwEl5"
    b"eoMnepnYAh7vpD8KV7sUVF+kYTRMy3OfVVtT2oR634+MMf8rGCi/MdnHxiKUL/Cbq2wKeirB65BLzNOMpU6DDS4N"
    b"jvvwdFUVEC3zjCg/ZZZv7sgBgdHGE3pOUXZltYLRPA0qGv3rthGQQ1NqJrikEJ1ShWCYgFZP/RAEZPS3GX+bdxrL"
    b"7QWYCZe6U4wADk5qX+3M88nZ1X1BFqyI1CoMUyJYq6fqa4HaTRfeBZ9skdy1O/GcE9+TLGS3R2um8A8DYXLdOybd"
    b"6MW9dqPRLwTFSIjbbplpMC3BwpWyPAHSD0T3OZd2p0EQTQRu3ngePCIkNldtKUQ28RPpTdSuMQklzVSdXyvVDOsj"
    b"wo/Vs6CZZalLUC614U6ud5zjGx0IsZ0ZG/6uEuU5vk9sMyz6b8ex4el4BR+0GZ3ZIFLurnRcZtQXio2QmvLv1V5T"
    b"vzJp2YBbWVJ2/MrJgBI+AS8+kV2mbtxag6eFaDCDItdBnYBJIAJAkrMH9DvygDj/XdsbjCUvKvRrB+So2eUl/bRB"
    b"zo6TRqTHtpdYEALA1dSQEHerhfiNN2uB5xEEVClQqP3ob+jnsddIpz+3OK6n7njIRRXd2V3ZlcRaqKeNwkSX1mFC"
    b"t9Nwn+py7VPnTrTe7QAaGuAZEqgqk0vDFqC7+3voPMFw0PSfhEhJOhofetQdfUqsbFPzGYdhGCuewDqCKpOvsEm6"
    b"7UGqYeTpB3xzPuITXrUmlOtkoGbAys7UCCb36qQlYt+5aaOcLuqrQ+bHSeTrzUgcbE13FWu0zpzTN4IDrwKTznxC"
    b"Z4ynQJzCIgDIM4wi5j4Eg2lBu727Mv0js6TEVYzLbKGEO4mUXYKjaYEHVFDr4GF39ndy5TfNv7apC9W6fPUuHy89"
    b"23lhuBcIi6D3g0+urNHWiAkRHaOcmOtZE3v7hsxNCfPOWTYsFOy1vJmys7JK/yR0g9ApJZm6lIcd4Twbgkh1bOd6"
    b"DUgCvaWIP9Rc/AkNev5puSeegwqh30QmFPpS8r0BPnrYt+WAYoJW1+mw7pQ9EQp46CpRtAAi6pigaD6l5iihZnDX"
    b"4DECTzv2nMrpouzN7twNGzpAU7LLzGgebr7VIE+GbSnu1GbwfseJ2cLXPiSJzdTLjqwV6ttnGSBtPWB4t9S977KO"
    b"zTgxm/afniOuxgVp/GkXIqAcvgCrPMmz8r97bnZKc/OgZ3mgzkBm6doIj6kTSyIfg0s5D8+6Mhu8SCIggTT+qnKw"
    b"rKycWGhEumxcmienLUdCtBtkH0XGyP2eNyRWN2hTCZWjQ+qGIBM9byBCqt7riepS0HJWev0AldZ+Xx0KX389cLkl"
    b"B9sMpMqBiukWCdCC/GSX2CoRd/4bjZ8Qp96zJrokTBl41SRXZBtSL74WzGbdeXmbtE9H5c5wyaNVM8TXwKSWOtkT"
    b"ziOuTZocEgpl/F48eqe2HxjuyXVKcVC6iBrEi+cv4uZNEgLPUN3zqlU7FkSSSUVyl8YloLXg6xHrDgl/2bKFV9yu"
    b"d44DoBLMBrdpfwFN5nD0y1qGa90D6hBJGqgIze8W3lzxV0SPPBvxSTpgybFovThVNPuoI0PV8rEVCMj7MIX5IPTG"
    b"Zq90fHCYY45fSz1FEmJb8wPXze1I6U6I21ACKh5/UBDlK3w6aHu8xRHCG80r4d90pqiwPm/TZ34sTx2oRzd5vX7+"
    b"Vh9pdHOp8F7EZpVyUTMof4tcSNrorc4bjryHUYIRjHHf76uPoml8Lw+t1fKq2TAwkIvXjaWK5lDFMfgOcc/fIGlh"
    b"l9AXz1bM6AsGezTr0RgfmNRJpDl6nCGY9Y5CwhsZiCzKW/JMXR23x7mYXtqMKEA4gqR/nSoofG2E5pD8iAX+RkKv"
    b"d6XvF94VEN1+TLc8pPjqxHaLjRqk+I3aqaEN9HZ+ERPmzrn8ozx1w/6MkN/Zv1HIsl32D0Ycew3EXBdaZxJPQQ6s"
    b"A0sP22m8jIKCalFjOOUI5FHCHfAVU6hrjzDDNQWrGvhE9cQ0vDSIHUiA9Tg1iqUyXDqH9dHul8IppK9TxuhHeHN0"
    b"9u7BCdSPaQ9durwlEwPuZQ2O7JOrG+qnwCEc+M0TvcAXKoz9N2tOrsooGP8FXL1s2OTzR0q8DhRXkwPS1s5nKUDz"
    b"zGw5XCfb7B4OOdbgC75xHA47km5/eT+ooP41CPWVa82lPqjNjJOpVyq/3l902bCaSk7gaykagAoH/DgMxFbWyrpD"
    b"ArUgnF4KYZG8h3w85ds1oVZIh20RALYIXSMG2CkLju6Lb7fTCiD++YgOPlj59hH/sm7ViScH4+h833/EBPlgeNI0"
    b"uJlNOsg4PVqLZkHAbvZ+TXRv2Mb9QY679Jw9nAf3fA1qDNgphZQCy18DhsxkiR1ueCA6x6CWsckcDGOAbEe6R4OT"
    b"xFMHB52/dgg1ClskFjY5BSNGXo6ZlsgD7k1OBfV1jvOW4RcKV0TVxW84LBJNKzHWBQW2zDxLVvwinz78hPPOTT/h"
    b"btQsiH3KpMG521csH1Z0xoRhyAb8l0rouZLklZURO/JMr77VtSI4Lh6OCFbJAKUlBXjFAit+ijDjcHh2iuzWayO2"
    b"eNcR5Jhy3sVyWuiG78fr8LJArqsXAtQRQ61w/i6WNtCAXbwrmS4UcuBFEl1J6WT9qh8T4ySkg3btaNEs2LhgziqG"
    b"9NuMpeXIg17UcfqRkMcmm4EegzOxg5//0RCbABdX35VPIXFSa3tqhHO770uHB+Y/q1nqkCQ3O3/Zen83jnr1ynTS"
    b"AqoRwrG4IKPQCLlivrosyLf7uMyvFgFlLBzc4aukvCUFCXXQV2Pe7AEyBA2DC4KcVIOFIUE3x2ItizwZDE1N1A4A"
    b"AEN7HMoI9f5O/mkKaVcZjZ3LlMH9PQNtaguq+zaMNtRiv9DlP1QFqPSlBD3Et9m4M4+ONbFhYbYy113/+P5YoQgN"
    b"Yzy+82Ekz/vfTCcTqu7r/LMWHm8aehNUDL9N3rAbQ6YhRDwewgaqVMqAHnfz+MHv22RE7HYSHeAMr6sYpYoszyol"
    b"DnACwZ2NJAYsa6wAjRcCk56OBC1kWkWg5CLB67C0gW7eJS30esj5HBzjNsl/j41t0usMA0RmPKj+RXJooWZmOclK"
    b"s9jh9YYSuWgGvz27DN7Wwx09csGLoeQGV9or4XP71/1wElA9/1jbyx5kCKL4HEAHwtP5pEv4zJWKmbtjyD758v2i"
    b"xp4Y+uIi0W9JHdWnPRMiqAlx1bGzpwwNTesmEP8IER/HsMzhJxI45nPUo08HJPlJz+HSGw0lLlGh5ttRk8gGCvbN"
    b"pKarIONkQ5LtXV40FbBtZ6Mx2djAlVUNOz1MhZE9eMPOAmyERfGJrO8bKTamEB8Dv7hgGHOANXQWk+l3G6qwWUGl"
    b"t8hYDINcJ7mtL09b0PWo61fETZlT0rDd2vHDUnRxCOgCsOO0EJIeKJNEtbXDhxa2T7vls7QhP0pkUJ3E/eIb3m9s"
    b"v98BC8CEng/FjZldmb51oBWvKBUjP3SHzNw/2WDOkzxVNHGHjjDFA0qKzrNOp0dYsOKZCHiaGBPhP2kpOpywLNNV"
    b"R0k5nRP0KsuwZ7t5euUvhoHcA2/09CgApLElaU5qr1lBfdsCYzDCV6vRGNYE7DtzPWKL+JCqzYYRFoG+kEzEQIcL"
    b"HUy7zXZ+yyMO19l1ckbMVSPGbitGuuBZG7eSHCZcHkoJ+ObvrusQhNGcTVez/8q+ceKMvOKYmsNP2TNpPbzm2SzF"
    b"uLPvhIqZJYGS9cFOgxOlQsOS4/ezV0mpkNnpP2NehexceaM+A9DEa25yoW0H6QkF/DVmW7svD9/TTJQovq0xapSl"
    b"PjtZDhBEyumbnmX1uethW92DYIvIfNJJYQZuDMosKPMeWdtCXvgtGnPqiL/R+aQiCVSTJUu7UTYFJOBFQUQwIDsf"
    b"WWDYA2OGbRUStFFeG8F3clYg/1jITiJMprOtnlFGHR2zs0lY8EBFzHu0tQvutOTYe76YHSupHfyO2naMoHCr95yE"
    b"nIbBZkb3KoZfoyUvf2eAAbwcFHMqOSwK+1rNtYZe4fbULj5C+WbmehV2uPKC8TtRIaFfWW9byWKmbXlEhVLGTvgh"
    b"AJHQGugkOGOmQ/6XoOrRAnqizMHnNhJi/Bzvaih8pVAnoJOq8wcnRH5PLOe4ZiA1kanOGriv4gnqlqv8+0mtqmvt"
    b"Tk6z5ujUaCiZRMeWBbO/oh7QEl0jG0rqnD/A1dvGUfVChgeoIrEGw1OcNvhXWNtzBAz2AU+/uuBWdOczyhlFE3Sd"
    b"AigW4tABGwzNc8A5H3ZGhm3sp/pHi7y7hY8h0DLEzR7hoIEqQxJtgr+6exGEXyZDif8iEEj/cVEbBlv3vJDGvaVU"
    b"fjkhytO3dKJ3Ic+BJzTlFS4cDAbaCH4wLJQ/pdPuNMjaPSfq5sE7G0optJDqhzN1Kqa0svAzTPvtgSkQfdtiIPEk"
    b"9DAi/UQcBffKL2p1uVUnfmfFOdmNtT1Ikiyp70DtMi9cGxtoQPrXuN9+pagrAqrfR6lVwFO8aUf8m+kTKv8sM1Ub"
    b"qzh5NKEZ+bIvOiwbW+ICXOMTxki/kNE/Ix6J/SHz/MYyEi5Imc6mlizHQOHH3V9WSN72aUS9RMCxLYZ1/EAr+BN6"
    b"QGFJW92qcKU2zhpnA6oNqgRAMx42pOn807bcbZnjMrtt3PuOblVV6A/0GjsBh65mwhWIo/vXBwGjkjfSO3bhf9yu"
    b"xF27AANqRwIiIk6yLco9dCXlQmoWffUJ2Y9DU8ApJUsEAXhxXkE42sBSOAOvO7eLtb6Mq3vEAo5+ZF643xyTHed+"
    b"yFF5knDwl6GQkjU/0i4tbsu+yRtAfIliSLfl/zBv5xyMkWNE13a6t2u/uBoATfgD23KWeTQny8Q5nhQqEt7pCMKs"
    b"TaTb/cFIukDuSLAyskHIEfh3ywmGJKiDfL+k30sgJFml9Nrf7duB631QwDiUBxFxqou0yKOUs2+PBb2qgIrrkZ8z"
    b"t0mBua6QAQou/YMd93rWE3jyCJiOVRSAvuvr96pRlTr8NkvS+ikYvVUYvaisgSHX4k8+r1Prj9QUjGOmfOcGgzgA"
    b"WpmfTl7d8h0deA+gyp1Po4JXehXlBntRxnh3zKAaJedS1MSSQcHT+j9ywau+2RgO07pTiESAZ8w+aZA5gJfL4QkH"
    b"A1dEgC2kLOBOIe7TCn08Pt9EahyULjKcy3XH4JD3JnsOMTn2lftwQq/mh4R7QdQTpNnbSy81NUut3gChaIsu7Kqi"
    b"CZQx4RTf4c55G7Xx+YIe9YGzMWf2hhNP03qGeBnD8cUEXKYeUgoZ6Cgw55oGgpkkLKSAJxU5elyDRQvoID83MZhb"
    b"hK5/KQO0gRBjNwGGGKSFjMT54ftkCjQj0k89h0U1ghU8kyu2tg7VIClHIthtdMXFDS7NQrsngQnbbWPzyCb/7z2O"
    b"utDmsMOYNssMUssmkx84LZ7R02aMDaKwx25Ghomxso66JJbHfqPXYQElUO3/D+raA8xTxBa4gyYsrAYQ5YPJLLFB"
    b"Nlr8IxlXqjjXu7OcX83uSYK75hVV8FLRQ1GTgL+ZEw8vSUu5a0PgWzAmMqwjKugL2i+gtgo2DB7uiW1H67FSzo+6"
    b"XOQ5UlGiN50UwAM846m5tb4XKgkrnjfQNacZO9QvwO0Ys7mHxVLhEq2i/ANC0yA5pe87LVZWL/YqVtkMzLq/IwzF"
    b"JQIWanhXPfPKaByRXRM3hcncrF1Fa+/IfTA46AT8ggO+72WKwSKfdswjNa5JDAg+VQU/8mT1q8A+C7qNWKFdw7Ip"
    b"2DTzAnReMlW5EdfyrKMnjf37kynAWC/d+qa5ZGbpw0v/adGsV8hz/ll/Ql9sa1RvRg8pocwsF3c+kz1pMX6nnSDC"
    b"2KtLvVs9PcDYgJoCv7zDnv5aJWY6gqxxsRuc/tmzWDukSnEDf3HS2YVQvWF0KZiDBTcMFxrM9gewg7FjEc+60et/"
    b"NhaqJ3funl7ysH+3IenjC+uiuQ9hq4QlMZ8oiL4+c9Ait37/oazhisNl+VyuI3VUlUebmjUC3UtZ+WyCAB6HZnbo"
    b"aonnpziQbEXs5E+UmYBiyzDXuPpPzKP0oIUyDN0D6jvgd+BGQUfPLNS2tX7+BBnCt/vaSlFyMme9ayg53mjPx1D6"
    b"iwXxubEI5W++vuyVYoOTztdyvohCeSyRIujOJZJvSarQ6Yhx1n9KimUTyqhEIl2jglLNFHjMUpo7vE+PkihHaOfG"
    b"bpA4hqj5qc3rhAL06jZDKDOvO3gir4LXFzcDFayLvBV9Wl0FZw6YqJ+L5mhaHI46uRnqXqoEZOPNTsdON6LrIIp2"
    b"0+JYithRP2x2TbzQ8M53rFoF4aGELn/QvzN/hWboGM1ijshEgIpq46RVbSNG+Nbgj2CaVCo0ZE7HNksc+zwuTF1n"
    b"44W59j2T169oWGtHafTjPfiHDwhH6+hZ1y4zblZx7UHCwFomqZKxDeIumwGz4Cz9U/GU5uYtXBcNdiVhXJ4u1RZN"
    b"hissiy5u5LuiAic37YHDmpruGk5KiMWE8XqbKuttlCDVNYgmb1s7yY5qcQ+Gx1YOiyt7MkOhsCm/jWq5jfxLRxjf"
    b"kCbY5PP44tO4Jd2Hoi1MKmeiK4UPt7iRbTGEfYsLoqb+yeTZTmXERV2Vl5RFERnAuiakALv8Kyd/FM9IUQ84e5kq"
    b"R+rHuhdRIHRGl2eGLD4vLsRuHfIv9b1B5Cd1G3JsESQr1oN3vh5OzMOxwcsyVw+obMrA3hXfisUWTjEHswygF8k3"
    b"8TnEJft1Sk9dOg9XB5LrWXivyiyvU5Cm0BPHRObx90rdfQ7oLzBtIHzc0PoGMlS7vZnq7Fo6Tu0HoHiqjSvrADX5"
    b"O7iAdUSvUXAR9c6Fhwu2ucsR3nrhdIdlWNyxcRk+CTh/nUc5JiReMvGDlwiiuCsMt2TjYKEuNHqwHZZghtnZfUPP"
    b"d3/zg1hoHhG0DBx1VbjPFsH8Jp1u40HHpX54S0XdjasWBbWpstVTx+BXOdr2g5ExmcI79cCDwO4e53c4UhEvhPK/"
    b"xe174Ez4pCnBw4gzWg1h5dmpTJpofF/dt2siW8qdcOXEHubyYbvGR40obEIdGEP5mNR8I40OBCkWs4wJXTK3Ce4w"
    b"aKmQfCWKyysfz3SRxaCeKJLVRG1dHF/GNzqi9VfmOlAR8s1GP3TCpvF/Gvhjs1Han2zcEdVnOpR8TR3uJJptpLFP"
    b"ob+hcqQJ/Do87+LySaX2E06EbxNlJSFylGV6LdK6bnO60afjuqLVfoVzGuXSWxgWg7J+t/J6NZ/WkvjlI6BaRJMa"
    b"PE9z5F6tjejT9uocIUD1BiESbJnuKsU9R+HDBib2e20Qa6oxFIJdyXh2qpQ8tP3+4Tci/l2iZCd/QI4Hn/7xE1Nf"
    b"9G4tdB2cer6uQ/3vxEFPtlSw+r92OKF+XF0f7aH6VuYw517t/KOjK1WBrZNrCWIb861pLICL7xi2Fq+6UJV/Zs/L"
    b"7LWZuLh74sC6+P3eJ7UvJEHhHL420aq16DtSKa639TulZqYgF675+geuCOpHgmJnXkh7IaGfW5EDkVqB81pcsth3"
    b"+cKwnEMxQerTYCT/sSeYoymJBsK2DitpFX9S/rb7H3qOhQv/QESaCuTvpEAB+toZQBv2hzoYEEmXstTga2oxvDDf"
    b"/paNCEW2QaNZfR4k6x3PyDwk7p36tIbucbeSpBqxOWY0hM9koMFeCDcAzpxd+Cc05EPUez/FgQKVzenB1spkW/IJ"
    b"JwhWs7AYauOOiFFznhs2MZ/CGC/LqMP6t3kPwD1+hA2ssNZDJm14ARYfGzTl2EbUa1RByQkQFIx1XuyxRVfO3sQt"
    b"DALqpH+6OLJTvs1YPR+rqhnGWWcOKBay8lSHHppZzMsdRr47h2wyqlA1WfOPdY+VuUUa7lN31O6YAIbWmJGStNap"
    b"OlNw3bCb0grF+WvE9nbd2ESug2nDQu/0QqWsrL5w1LaaEbNi6Zd7mInhESYaWdzgq2RBNB3SPax2BKEqgsPc+Nd4"
    b"4ikVxia4ewKjnOm+m17+lt0WBIpaGy3qUtcl5DSoztQ4RdLDfoCwv+3mFEc92gIJQEohxJnCggsDsDok8zE9bOgY"
    b"5h2vVYFzyYUw0jHDg7og7xNH1RVDMVinNh8fxsGlGFANVfMZrmVgHVFiSl4F6d3HDgmt7mczMW0X4yxiq6gsZgLp"
    b"NLV1Q3wHsbE5+yJK6e6qGWWiPc3pE9vgF7L23Pxit1hfj1pdnDFeuNhMaUSgKc+dn5mVfJpuWHsoCZmU1GnVpeBl"
    b"KPsXv6E97rXbdnNT2keOcEm+HAQ2GgCfti/bhNTk4l2Pnm/rQguGW/BOR01/S6BtiLVNmqwk45/42xBuL+d4EA5Z"
    b"VzpqWSZ3RXp0VaBuUmAxZy/dCTGcGJBVc2IwtQuIl26SzH5QUiNDtdY0MuFFlZ5MY1QDeEJO8YAAVQAMAC4m5yta"
    b"3L8EJdX0AAAAAAwi73F6+Su/AAH+cYCAgAIXMZ7xscRn+wIAAAAABFla",
    validate=True
))


def f(window):
    """Return the chosen position, indexed from zero on the left."""
    assert len(window) == W
    index = 0
    for letter in window:
        index = Q * index + DNA.index(letter)
    return TABLE[index]


def bound():
    """Count words of each least circular period by divisor subtraction."""
    primitive = {}
    total = 0
    for p in range(1, N + 1):
        if N % p == 0:
            primitive[p] = Q**p - sum(primitive[d] for d in primitive if p % d == 0)
            classes, rem = divmod(primitive[p], p)
            assert rem == 0
            total += classes * ((p + W - 1) // W)
    assert sum(primitive.values()) == Q**N
    return total


def census():
    """Visit each context as first base, ten middle bases, last base."""
    size = Q**(W - 1)
    assert len(TABLE) == Q * size and max(TABLE) < W
    contexts = charged = 0
    for m in range(size):
        # The four prefix indices are a*size + m. The suffix indices
        # are Q*m + b. Every combination of a and b occurs once.
        prefix = TABLE[m::size]
        suffix = TABLE[Q*m:Q*m+Q]
        assert len(prefix) == len(suffix) == Q
        for x in prefix:
            for y in suffix:
                jump = 1 + y - x
                assert 0 <= jump <= W
                charged += jump > 0
        contexts += len(prefix) * len(suffix)
    assert contexts == Q**N
    return charged


def verify():
    assert (W, K, Q) == (11, 1, 4) and K % W == 1
    assert f("GACGACGACGA") == 7 and f("GACGACGACTA") == 4
    charged = census()
    lower = bound()
    excess = charged - lower
    assert excess == 0 and lower == 2796240
    density = Fraction(charged, Q**N)
    assert density == Fraction(174765, 1048576)
    print("w", W, "k", K, "contexts", Q**N, "charged", charged,
          "bound", lower, "excess", excess)
    print(json.dumps({"interval": [str(density), str(density)]}))


if __name__ == "__main__":
    verify()
