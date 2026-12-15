"""An optimal forward sampler for DNA at (w, k) = (13, 1)."""

if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from fractions import Fraction
from itertools import product

DNA = "ACGT"
W, K, Q = 13, 1, len(DNA)
N = W + K

# Rows in increasing order of nonempty minimum masks, starting at 1.
# Each row is a byte r, r position bytes, then 3**r offset bytes.
PACKED = (
    b"eNrtXYmCoyAMVdG2Av//vSuEIwmHaLHO7BTdnZTAg2C4r0EPanuke1b2vHae55vP4+Zn+ePPzJ41sbHPYxTLc1Xz"
    b"PL+smRPzsrz5IMvBWe7Lu3REOawa60rAYBOJslyV1KiEVfxJ6NkLdAgwxOcFfiph3SQyimHKOiHyq5yGM/H7Cf1O"
    b"I9FZHX+Gfs+99XvuoD3X6vfcW787pCFFo6X5YrRdZQItBdLISt2kXxVsXjmcUE7nWdnQ2TekdMIaujyxsNg1Onlb"
    b"WFkc5nEuY853AFJ0bV5MtLB+tfmPRD6s5SeNlJz4aYAXSQ3RS4mK43cB5QHA/0RkLzVhSaTlthpciWPrVubwpPcr"
    b"MUiVlQk062sLai6HJc8BzhXATEsgmnU1LyY+ZNbPl3FDqgXGKGXeQCgV7DdKUaLEUpZU1DtymzWKslQkVDOgCvYq"
    b"Yalym/CCR2ZGF9bSCMMVz/ZpcQ1Wzz4ni7Qmxx0B5THt/uAjBvEcpvnxklp80ih1hvgk4Nd8zdf8aKMS4mu+5mt+"
    b"vdmaJWfnNoV7vP/jc5swt/oI4evtnwrhG/7D8h/WzWv7/dp++/Ax3/g/OreJG2S+maLKRNqmUQ3tHtWJ6A6oerfM"
    b"lDd1N6XQszHsDvjXRDZqY9+sOaeHwW9KMClScTKs7oDXNH9UpTvkAs0VAkAr3n7qBnhZ/6ophmnoMfJnAZn3rM1X"
    b"sT+t2Cr/mdLqqRGQeWz57h8VWXRW7LTrRAAj7wFNknZJ8NvCqnTusDAlTHEH4OHCorv2qLe7viqXNB8WWZ2LdOcO"
    b"h9NxLSQyQpgXEc59QlRYwC0ZYd9DrO6A2AEjzokMUXRv2Y0LRsQ/kRXSXDiiDVAgQJkARtZtIke9ysbwuMgyuHea"
    b"QZI3uJGmS3ykHP9DRuszrK/IP8/guax1Ne/XCEgMY46yviJ/za/73OnHPcRyhHNGyhDKEtniZQ9QHAX8uMjFGK6F"
    b"EvWTIn8V++qv/AcVO7DOAaYsT6xo6OQ6Re+el35F5gyfgRE+3UnkI6ssVw0w+FoPAH5UZHGZyCKmJ68Xo37rtbfZ"
    b"LR7uB9wLby0hV1jHwxK9Iy++IiMzrIvV8BbNIoLGwqLA8h5jwiQpJMoRFDmiL+CfFTysInGPLeM+u0L2dYr1ScD/"
    b"R+TXXxd5EDar03Hh18u8mLg/UfqbiwR/9fb06h3w4L+6fl36ASup+boUsJYV4nyf+fQa3sSI8Ho3kSizgsdQXxDC"
    b"++Kj7hVWN0Adh/g9oBdVRJFDqN5ml+UQcq/wLBIFHIHIiGQrYCB1SKnAEuiz3CgyimFGZCxws8hc23DC4Qx+02zf"
    b"qfUqfQFVd0C8bipdIXIboLpfZNUcw1bAZHlSARCv2mgzbAFFnZW6YY5lui6ggdULEBOlFSL1RKjHoZaMCVFBawIs"
    b"uwni3CgyC7cS+XbAlmTx7dOX8MtbUv0My0ZEQuyw9ozwi0dE4kWENTtuJUszYGEFE2HZQIcTjykMPr2TNVvw9VoE"
    b"2Amwsk7wzSWEldWS5xZSNgP+VJHVZSKrRN8Xq++ivBZbVUMta51qaRSQFdOMpU4BKlVqLzDvQfjaSp/KyH/LpEDL"
    b"hEx99vIiM6xtpaHTjuSD4xQuKmGZtbsNSMGnC4RygIilohvVDKgIMgdEWxuIdsSqNiylfJNAtXiRRVoFsrUBVQXM"
    b"ec9ph0Q14eKN+JpLRxGx2X4ylrVJWTuABV/nAC8RuWsMWwGt8WXcbPScoHifOwEve2Oj26N2y1jpdhqvw7rlOLvy"
    b"FM+K+RoiTIDFagNmmwLRwEoBM/P9IpnCT1i3AK4eJBAVVmsMcf27JpHHCdoucgkwM6d5h8gtMVzXC0Q22u73wMcW"
    b"xmhOGxQvZOy4OyECx76YaGExQIHsjQUQxhdlvRBLNAMSX6WwXGK87L/c0QNtz7PScINkpdt28CvxcAAlKiyR29DE"
    b"hgPiVpJkoAC2mvAhgVbAsJlFyKxcNoL7yTabpEm36pDBFIyZ7qCJP4+Ee2osYudULdWbdbo/e8NISTl01dJhSY4S"
    b"KA6eZPujjYCqDPjzRabox0VWCaDig++u9YO0PVkclBLZDvP/0Q3otW65ju8dxYVOjOVsmiOMQ10bWPeJHKORXYe2"
    b"NqhTo8jRzeqG4Tf9bkyTo0qTX4Sbxgqai0k7lC+7awGEFbyeyAO65Y92ASRZ4Zvro5xbkLubmonwpXQ5AijEfmp6"
    b"4fPjarAYkLQPhSAEbcuKpLGbYfl4xBarJwS2CY1X74U4hgavOAIIjWfS+k3DMq9r475wQqDhZ5WM/oUaRKGDUdjM"
    b"RcqqmTAqDIPP0UZQlkBjjM2ANQINV6pL2outo7pvPZN7pDsofgpGSk5EjmREjZW4IUHYVybEDqsvYIPIF7NkkSXl"
    b"EUBZZQV5f7bIk7wC0Oj4x+9Fm1Cu0tq8vY1OiJ8G+AGjyxa6D2C01T9U5OkSkVMWdTcoU3s4LfelzNdcb74J/cG0"
    b"ti0kXndcf6clvdNzsefO0rpLuXNmpT13lj7mXkjDN3/Bf3yMf1M/Gb75mzsXN/iH+xeWrb20LOZNCMyCybhAEJYs"
    b"sphZEHJwzHwtHnDpCEhZJNl8srddyKncX3n4Kk/UZIAl4NVCW3OiytItlUNop6QNloTVHbB3Lan7udQHAbs5ukrk"
    b"zoCt4Q6m0RC6m6g3ljFQzyV9ygprqq43rYRVYnUHDJGfEoIImPG0I99U7+y6EEr94En67iYHnMqAsgxIw7pH5CDX"
    b"hASMMZzSz8QBp0m2J+YUkYtH1St0NDx/pszzJDRU2rvdzVyZr39Vl65/IVYqx85VPdGX5kXgu4DdY/hhQH0d4KDg"
    b"nrepPHx7joUcTfyNnAkgpmlKPFnWFN20AkZiwhFELOBMZCxpv8tyZIAuV78WR3EbWP0BrxMZ9adLY9rTDkseASQR"
    b"kNnB5/aO/S8TeSqLbAxkbQyStgbKDaqpZb8RqrenSLv6eyKVPWZ59EyTrgZIWyEsLNRoyFwqY+t7V9aVjTrF+vnG"
    b"N3jgXtPu8K/Xq8mZfTFRYrUCenc7gK9SArwSQ6x8XBxYhRWYKcG8BI+chX0dAXSsibMiYd7ZCP4qm6mRRd2ZJrZJ"
    b"UhhdSRrGfVrI5TEZwDdNG09wFnoPALqXsAnL8lA/Qia9DBhyVMXByJkNRs4HByO9f7hQFvzP7nfLYGT0L4n/NVxG"
    b"G/Fmhg9P/C0T/r5/nHJheb89WHpa162INm9qwN6+YDBRZDWYKSFaWB0BJ/+zRFR81QGzcfOJbH+hJIosIKfwfxtg"
    b"+EwV1nSryO7HFDxnWNNZwCLLvGjKY2+anJUmLmc8/6SBTLzjYPsfES2sr8jnYnZFIg5PX/YfTJ80oSqs/yMXfFjk"
    b"G9PwFpGnHiKHuFlA2xW3+j3xrDQRokPeLABOxR8nAZ/7gLakmNpXdsUump/Hum4MTaIxBsl8SUzIdOlgsiyQTH6E"
    b"kY0UMAaaAuJOeqYvEZPl4c00sXdjuTc1VVYboCccm7Kmx3WAw2R3pIUBqfoantIYGxlTkyS5e90rHBtqeNCIvV/T"
    b"wfixfTuOH2zcXECGdQ5wl3W7yO/EsBVQuZkYq7yow460vaU77PtHaX+8wgJLsE8786XeYrZH2RdwKgNmxiuyAxoV"
    b"Vmm4wPdMY4pl03BvxGMqpTyKPQ9rahY59nwvEJnFkBDTGZFLYdk+OxqOy1TLpkm3Kf/rJnNfwHycwrVtP1D8YeJD"
    b"gGpvVkXSwV+bGLpl1DHFq7BSZ3nC58odN4cAw/hqKSybWWYjeK2QwEky5UqFHG848sA4svkEZBi5MiB8lBUGmek4"
    b"58TLGl8iFfWAloR1wBUBZsIiiVUprzKPymnwsSQPvbV0iVk663ySlSwWk2iul60sqyw6awIkvgqsiaxHS6sJNbxc"
    b"slxbEJMpyOzsXy9AWvGUWdPUvAzPP2uyHC8zNuCS069j2lkZ1WN9tM4tyo5ziQVWd8AzQyLp8s0Cq3mM5dSQSBPg"
    b"VAacfCbDutJetk3vl23R/zK0dnRWOhVJaz3Omo5OJu446gu47jaBh6Qt2KFKmebR1ShhPXOy8xgtdSaLoAusRJWC"
    b"TBBWwxp8XV5SkNpfqp7j9uCVA5/egvu4+WnYxuUuk7qk1lXKvGVCBYeJrwrrRwPeZirRUZR/l8jNMexqKrnb7nlz"
    b"t5JswrkNeJZSmFgwhxA1VrCxlgrQVCC9a/iJlmyXWN0BcZyZOSlyYCUxJN7gt4vKwlkhhijt9wFxQmXD+iEi1yN/"
    b"QOSlKHLQXmsO7wHttZfUPnDod0uyHzMVQPopFf4CiiYvJhoBlwqgUujDnU7w2S79KzdZPH+vyeL9+9/e/16TZXYh"
    b"xMWWc1go6cOnixvhiTODsJjT+/dNEbpzvbbYMwnfneY349b2PJsXEycM8jhbgwnkrPjjJGDBCw3GyDUTh22AOxIX"
    b"YziTtF3n6Jr6WTGrGRD74n4C68eIPJdFnjsAotQwcCx3xye3lHlmS4VzjyrYU74k/nPhzzv4h8OH64NGMGIMZ92Z"
    b"H/Y9Z8ZTpjtgxbB+2OF+qGul6s+asD4p/GxhfRLw/zEg71+T2ptsk6V9lAVy1yPkLrqfDS9WethCVdsdI6TJElqq"
    b"JfM4xYpuEqMazeM9wM2+GtbZNVxPVyRVSr0FkcsSbZaF2lLi55tfdgPM3xC5uxk/aCopf87XOTP+ePNV7N+l2D9E"
    b"Acb/1PxBkSuG9ZJG/TVf8/vNptmul0THEA7tgg9DL9DLhjIiEK4ifIrNBioJzrJWvgZ54soEAKEwwr5MjnyOwIJw"
    b"WwCDY0zgEo2xcOfBhMcJN/QC4su/YUZ8+uhfFdxkAlchbFoAQ6+gqoFwKrkumw2oGGdZK6+1K241hps9GCDc84Hv"
    b"GWoBzN5OFAFzFxc9Y+7JXzBSEtnkmHU8LLJPQ8h5DFBYQDuoO94lsv3Ko4/hyGIIOgCDDzSGxiYbQww4jkXAccwD"
    b"josZ7iAi+/QZBfFOAK2jlLVJCr4M4WzG5Y5R4buMwKOlcfAJRrFANwPhPoh6bjbwWTjLWvlvpp7o84WJaQboZ3nj"
    b"THELYHblQATMLSpYozKqhIizz6nIJovYq2GOiexvloGsxgAXuM3aXlF7l8jhch644YnF0F++bZoTNIbGJhtDDChE"
    b"EVCIPKBpJ5ngkMg+feAm3+CdAFpHKWuTFHwZwtnEC+e7KbbPKb9SsW2D7rTIqWJDCQosIL6K/SHFNqk95hV7+8rK"
    b"sA995TEq9ggfNir2Vv3asG5W7HIlNUbFNm2W44oNImcVe1xsWr8pMvSvwAaQmxV79Io9MpFBbaCZRkU2qbHZQWok"
    b"X9nJFVpPDFCIkSu2DWJ0Plx31IkcEgoVBaC9ETBh2SAcoECrCOLgk/ozRlwfxPgVuR/geCSs1BcMJKx/xoQC5s8K"
    b"3nhTj3Y3/eQXXxg+XkbMF1/QZcJvLQo+uZKYrEbm69HDQmzWUq0DFnwRVlydLYurq8vLiM31mbUVZZ5fXiasG5YJ"
    b"l2974OHHa0Np+OhSbndba59lwrnwc/L78Ln8pfh5nBrfPzn+nvw+DYTLNmfDH90j3f+f3tk2sofPRvz8C8o0u6BM"
    b"n7ugbLjnpq7R7W2Ui72XIcx22FHwUWICsThRZo12MD37SvyTOB4JSyIWBxzLgPbFQjCuY42nLrkZ0wf2K49hVimd"
    b"SnrGyaSntweiwqoAjshXtH4mLEL3AByfZE1yfPZK+zFoWZyStCa7+k97e504SFm68I52/n4MYbl5UEcTVghFHwIc"
    b"dXSNWfDboTkdoZksY3BWOE7IMlFxHLICJVoAJc6aPNMjN9kmHUoOSLgbzC2BmgI3ZhreksUZSrqKGT/fY+7r/rc0"
    b"cqfkmUEX+2aJc0btvaPy8J6osK4ARHFVzj4QFxkXCiIYqxTDFkCVAKoQlrpZ5EioPiJnfRGWgvJDDuOpLUC8dDnX"
    b"YFfBf1Ko2xJq48+2bA+bCsaRExtpX2MzBtbIWe4HWBjsMbPx4r1TZDMlhvJD45Eof031tqYF/DSgCuuTgIdkGf2b"
    b"DgIGe8g0ymVnyvLROwyIv0WJda/ILTFsB/TqCUlJAT3LYsKBkSFQhWqfYxVHcwGrkBuIHy68KWvEbpoBk6pQhSBU"
    b"qD1QQUmbQbH55f+ygjIkWbGzgZqs7awzjVPe+9GXNmBjWfg1nzCtNf99gP+PyCr2xe2psbHPmnbFK73091OgHG4P"
    b"9FrAQXh5rl98bcFwcbEz1J5MWxcOtq1008aGzt1hncZ1K+++JqyW7mylsiYsxROq1MT3z1IawJhNwqUd5/0OuNr7"
    b"fAZZS5pfJCViPpIoQ8lMFvNuZCgUts99256n+wJmOWFxPTxmL4ZZ4y1hYTeFXaC8IOel7mlodUH3sPHwtWZ3hwfr"
    b"w7Ig/vqlQ/lx/AKrAjgSX57wgUXW04/QPzsBjgTQZ86t6hv9Ki9YnY7fFanG6t15NmJtvx3L0C0TAP6Bz48HlekU"
    b"Dp5/cjnUz9wQFp4uGveLq73x1pA+m3Y8Qnv48WDEGAhDj8QSs0ZCV2qezIhEKH5PdV6Cil/R1d1jnSN2ANMxgZRl"
    b"CaPcsqWCKdXnbOQRcGO2aWkWppMtmCXJ/AlXvXoYJNfWiBUTAZtqRKZOzvawVcpCPexqA2pobUkUsqbNii3tpjDy"
    b"rKpfHH4M5x9j/vZZwMnzgE00bHkzNits3jrIWsLSucBFzkph1VifBATLgq8iqxpW8Seh6X67VsAQn3U3rJtErsRw"
    b"PSVyOQ0p2nDXIz8e4vvHhr53Btf8GO2igPkmo+2LiRbWJwG/5lebYV6shs9be3We4QUTdV6paLPR1iUQFVZ0s2OU"
    b"C0nlWAS9DVDlsXKi35y5/5yRkhMtrE8C/j8iGxqyduVgCeTV+QlEjeU9OkuwZ8gJUWF1B/yzgjeedFx45i3ZViw/"
    b"I3Y0sljOlsNSjYWvaq7Odk54lm+dEP3uo2x1a6qcRNv6lDXwLVIifkc5y8wHzX/rJsCQU2YsEAG09CBnIzpmpOrM"
    b"Ml9wRlhzDI2ovMFXczi93LtfsaD2iPLZna8PP1OWO7wd3HxEMfz+l7OjONz/mbOG4bxge8/cQ0pY9ybLBFASERVW"
    b"IyC4NYSUnCVldCN7Az7oNq3Sdi2e7Htrn/ee7ZO5wap4vpHflh2Jcyy7rXf/rfi6GrAceXycQ2a7coFViZVicfDh"
    b"ubAKrES0EqBy7i1RZv1IkRu/L0+osshKYWErR/vxzX/ZQg3OglIx3TJJU9zXLtp2tkchRKRdCgosOWF5dJFuoK8B"
    b"4m+ThBVYIt2Dap95Z9O2aGRRd8mnyO0LXNC+QF5Q8n292TvJhvf2BYMqieK+YKMstvbqf9uaEIg0BhMfAqyGBYIL"
    b"5h68BOLdNCjHUxR/nARsEFyYR1RbQ7mndRe40TanT0JKiKLMERslLSW81S6rGVA6x1Jylnmpm4AjOwDSgmfekkGJ"
    b"xnMWmt2hjKuqn0zsbFhv8S+j/8VeuyUuPWzCHuBICMTpC0jTvswSolL18uqXJuv5ZBf2dl2BOnlM3zFLMnclliyf"
    b"LXClKk3v3nb07ky7G67WYcOS1px40/x8wA8bnaG6Q38NJAjcduS03A0pfJPlaiPlww/fZFiMaAQs+ToHeIXIfWPY"
    b"CmheM8ZmNPweyX2OkhnWo8Q6C4hYliyMr127OIwep7McPE4nfxzOkeN04CQwO+q/mKmpxbzbX/sGIrAMDQYRkSXz"
    b"LOltZNbXJwEpq8MpQsdvZ7b5awIzT2Hs3/yw7zkznTLdASsGBH/zPPI5IX7BPYt77fK3r5a205XoqNqqaXZXauu7"
    b"NlD4sMP2bv0P8/cB7zlzTvG7A76ZJ0LoqU1qzuWknybyoaj2Kk66A0Zk15M9Z6A7aV7bi/LEh8scu0zS/suxHLt/"
    b"Wfpgf7/mx9dHtlp2yg6DcYFwP2mdDS48y/GCzYr8gmPvg9inUIzL7LJ+cYS1zrQsWIywr835sM5WdLWuyh8Rr+hZ"
    b"8YalVnSM/BrPOefTdOB+e3zVHBp6MCMAhVUgXFn9mjcbKGk5y1r5YviFS2QAhDIQ+zKF12sCFoTbAhgcYwIXrYwF"
    b"XF9YvhJiGjSI/keOZJ/wvc4qNo5gNBi+VSDcN5FkQQhhkX66xDV7WBzIAP2yo7h0qQUwu7QqAuZWXb2i+siEiMuh"
    b"UpGNysjpsMg+DUH1GOBsAW0farpLZPuVJx/DicUQdMBmFxZDY5ONIQacpiLgNOUBt8a3bX4jkX36TDPxTgCto5S1"
    b"SQq+DOFsfONo0lpKndfvrfq3rMLH1vmPbQBBv/XrpYl+by0UC1jQb93wsXUH/fYxzOh3FNk09mgMdVG/PeA0cZEn"
    b"L/LGmifdrN86SJqIrNPU8CLrqn5rr988hl6fsiLDR4E2MNJvrzabr2kqAib67QCn7f9JU/126TPNDhApsQfcWHPK"
    b"0la/PeH1e3dx9n9mJnR14wu3BbdkcoR+wU9nPG1ZGi96oL8Sx+bPK+ckYSJfOtLRB/WrIz7zpRM3Or+KY3hBW3Aj"
    b"lV2ho+yLjbIseJ1NdAS1v+VaOuLitZgwTKNUsfe+seyrDGn/9y9huR/Oon6c/26YJHjnzoWJWd4GolY+T9etIK9t"
    b"8tNxR5/rf86hH1pkMQSwQV7sL80IytKO0PN8ErDAsjQ7Rng+eIzw/N4xwi7ZcQLS9+wWz5hw7PNhwiVB+IaEFdKd"
    b"EzuAmiBnwrL/YGF9ta9hdua1sIizZC9EdsNNsOH7Ezqw/F4I85ZZ5wCrLNBA2K+A1YfmEq5cesbfMbK0Z+mwBSbs"
    b"jw5am8nkhVJjTp1VWLv7jfe9XLLZ2Gnt3LZrVPl9qCrZaxRsrCrPfLtJbt90vjzQTfIOs9hwWyMA9YDOp3LyvXWe"
    b"RZ2xw87TbVuNG2Zb1Ul7odcZFxMzJlzg1hHZOSVx7yGJ7eSesyu2uP/DK7bcbppkyc+la390iq/LrHOAWRZyBEt5"
    b"Dm0mYkSF1X3vzwWbicyS2fWB1zBhR2HHVLr64kFZdA1UfgGFDys2cSlRaJkqzqLumjY9nTneHPJUeb52Yk8+V0b/"
    b"3h31r4J9cS+DXZtaWfEQu3DGgYTFEu4nZkXCvBfujyg/TWlq9WRSqjgtZ0davQNVZaG56dbSk3+nvdKz7TtPRX05"
    b"6x/m2cfFDBXafwWk3hqbPjgl1F0psT3j3Sufbz9jrP1WttwDq5LsRjZyNWPLfYrtrIDsiQUT/rLjcBNlxg29pXIH"
    b"UC0l7ygs8w6/9Xn/8KmGhUW1w6eWi4+nqQwCVTordVYXwGSkh/Rp0UgOfnrdwRmPigjhw5ahGc2X+yMDInGGhbgV"
    b"X6s9jWD1hxNQDmU1Aq5lwBiW/RBU23PJjQfY6D1YhRMw9k7ImP2gUPX8Fj9MVGbRE1KS7mz7qR/nZRKdKs53jnWw"
    b"PbHCLcb4pqJH5hbjN5v6/myDwRsRya18DZS9KtkWuc4a8SK9xD8LuB+8R0QsS0SlRIUVAXPEGcBNVvumRkA6CHGI"
    b"Nbjd9ILagS8x8LBIkqfsK4yNnpXaxz8S74gsBFYc5jDahzQXACd4QgyRRxMolzgipplA0eCG5+5DNxu63OFjIEaO"
    b"vuXg59P8MX8ZQVjIDMY6ZJKcVsMJoksmH9aM9VMAxGjYx+Ld8fzi9QR/B5FKXzTPJ3dDjrggasAV4AM5gZRqWM9p"
    b"ThRHYhJE9jILLBMlapmU0qLsTJQBgxyi8OnAAjo87Wsmt5xQ4nhiQMTQdcFmOXQUi6HKza7+DJncqSg9dmMrJNz3"
    b"dLmXqb3P7LliYfA132BhglmbNSqfwxZcImzF2FotIpZ6lWAxkLwZUUrR84LHIi8xa1o/tld1z+cltSAlCnKXREbK"
    b"YGnBCgpLYcBMFvVckZNXsFI3G/O0/i4UMdvPg5n8dxuB1+GHc7sUWr0clzGvK+wE2mzcZh/GslaZHUNoIIUBwqBM"
    b"GKJpBAyOMYEPJGcs4KJBIEbEsaNU5C01nvZ8o2Mi+zSE8pEBLu7gJbFYZ7eI7E/HghgKFsNwetcmCY2hscnGEAMK"
    b"UQQUIg8otv9NcEhknz7mD/JOAK2jlLVJCr4M4Wz8uVt/xoRzuMjwXH1zr3abg/Oda8OPcz5p57rHmVi1wQXPv2p4"
    b"koePz2LB4fPzVnqN0+XCz8nvw8+dEqUK58HU4k9Pi0n5e/L7NHg3/NvPo8kOLn1yc3/7rEx+c79mm/v14c391v/M"
    b"9/YzopUlCeuNnfPn7+uYh3f3UmubaifLFJjwCO3LMSGiMZcm0XfYdMK8WVYgRo/miDnaZAIpsObtHcc5DzgzXzOS"
    b"gbNmxwyCp93NIdC2kzogm11W6NRiN5Fo6MtmOspdATMDaHF7H9UGYuzC74xCYCLHegQ3xY8+DBW1KzpNAm1WpjSs"
    b"he6Ozn9yNjTSQFQAg/bk3CFWdYSGRa8ISJAGrg21r/6mkcNPM3MoHlAZ8DnB7cct8U6F1AioseCuduZTT7qhdfio"
    b"zOJqNousD+4X0O/tFwj+JfEfp1M1m1rUbCpRs5W4mL/v//2px3xN/kumHpPW4cHJmWV215WmxfcYaFvoj8gmvO5O"
    b"3MTeeLHHuWDvjlgqdUu5rqgBLm0V21ie01r86LUPzMvkrtvNNNHyxBSIydnaI22yKYQqyhFVr5SVVqUhGRhgtubN"
    b"hUFc6aAB/Y0af5pZ0GXfwyeHQPRbQyAtl59e2F3Z6jDfbC9MIIUa1jsYcAsasXR0oIdao9iHqXVbXayzlbLGhA7p"
    b"eFVlPL5XGCf+ze8jepqfqVdoASzw/XJlLj/3bypXgb8JaywMTq+hWJn+AXdSVQQ="
)


def read_table():
    raw = zlib.decompress(base64.b64decode(PACKED, validate=True))
    rows = [None]
    cursor = 0
    for mask in range(1, 1 << W):
        r = raw[cursor]
        cursor += 1
        assert r <= 7
        positions = raw[cursor:cursor+r]
        cursor += r
        assert len(positions) == r and list(positions) == sorted(set(positions))
        for i in positions:
            assert i < W and not (mask & (1 << (W - 1 - i)))
        offsets = raw[cursor:cursor + 3**r]
        cursor += 3**r
        assert len(offsets) == 3**r
        for x in offsets:
            assert x < W and mask & (1 << (W - 1 - x))
        rows.append((positions, offsets))
    assert cursor == len(raw)
    assert sum(bool(pos) for pos, _ in rows[1:]) == 212
    return rows


TABLE = read_table()


def f(window):
    """Choose a zero-based position in a string of 13 uppercase DNA letters."""
    assert len(window) == W
    least = min(window)
    mask = 0
    for c in window:
        mask = 2 * mask + (c == least)
    positions, offsets = TABLE[mask]
    index = 0
    for i in positions:
        digit = DNA.index(window[i]) - DNA.index(least) - 1
        assert 0 <= digit < 3
        index = 3 * index + digit
    return offsets[index]


def necklace_bound():
    primitive = {}
    lower = 0
    for p in range(1, N + 1):
        if N % p == 0:
            primitive[p] = Q**p - sum(primitive[d] for d in primitive if p % d == 0)
            classes, rem = divmod(primitive[p], p)
            assert rem == 0
            lower += classes * ((p + W - 1) // W)
    assert sum(primitive.values()) == Q**N
    return lower


def census():
    contexts = charged = tests = 0
    for mask in range(1, 1 << N):
        left, right = mask >> 1, mask % (1 << W)
        free = N - mask.bit_count()
        fillings = sum(b**free for b in range(Q))
        if not left or not right:
            # A unique minimum enters or leaves. Check every possible
            # offset of the window that does not see it.
            assert free == W
            for x in (TABLE[left][1] if left else range(W)):
                for y in (TABLE[right][1] if right else range(W)):
                    assert 1 <= 1 + y - x <= W
            charged += fillings
            contexts += fillings
            continue

        # Both windows see the context minimum. Overlapping queries
        # must read the same letter, so enumerate their union once.
        sites = sorted(set(TABLE[left][0]) | {i + 1 for i in TABLE[right][0]})
        marks = [bool(mask & (1 << (N - 1 - i))) for i in range(N)]
        assert all(not marks[i] for i in sites)
        covered = 0
        for rank, least in enumerate(DNA):
            larger = DNA[rank + 1:]
            if free and not larger:
                continue
            weight = len(larger)**(free - len(sites))
            word = [least if bit else larger[0] for bit in marks]
            for letters in product(larger, repeat=len(sites)):
                for i, c in zip(sites, letters):
                    word[i] = c
                s = "".join(word)
                jump = 1 + f(s[1:]) - f(s[:-1])
                assert 0 <= jump <= W
                if jump:
                    charged += weight
                covered += weight
                tests += 1
        assert covered == fillings
        contexts += covered
    assert contexts == Q**N
    return contexts, charged, tests


def verify():
    assert (W, K, Q, N) == (13, 1, 4, 14) and K % W == 1
    contexts, charged, tests = census()
    lower = necklace_bound()
    excess = charged - lower
    assert excess == 0 and lower == 38347930
    density = Fraction(charged, contexts)
    assert density == Fraction(19173965, 134217728)
    print("w", W, "k", K, "contexts", contexts, "charged", charged,
          "bound", lower, "excess", excess, "shared-minimum tests", tests)
    print(json.dumps({"interval": [str(density), str(density)]}))


if __name__ == "__main__":
    verify()
