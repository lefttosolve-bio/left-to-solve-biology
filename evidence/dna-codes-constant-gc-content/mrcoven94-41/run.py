"""Exact certificates for A4^(GC,RC)(14,3,7), Python 3.12."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
from functools import cache
from math import comb, perm
from struct import pack, iter_unpack

N, D, W, M = 14, 3, 7, 868064
F = 4095
LETTERS = b"ATCG"
COMP = bytes.maketrans(b"ACGT", b"TGCA")
EDGES = ((8, 27), (9, 24), (10, 18), (11, 16),
         (12, 26), (13, 25), (14, 19), (15, 17),
         (20, 28), (22, 31), (21, 30), (23, 29))
# One bit per (weight-seven g, low mask in row A(g) XOR 8).
PICKS = (
    "1P8Alf9WlQAAlVb/lQD/1JUA/9QAlVb//1aVANT/AJUr/wAn/xcrAAArF/8nAP8rJwD/KwArF///FysA"
    "K/8AJ1EA/0EAQUH//0FBAE3/AElB/wBF/0FBAABBQf9hAP9xGwD/EwADA///AwMAB/8AAwP/ACP/AwMA"
    "AAMD/wcA/yv/////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////AAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAACf/AOT/FxcAABcX/+QA/yfkAP8nABcX//8XFwAn/wDkSf8AQf9BQQAAQUH/WQD/UWEA/0EAQUH/"
    "/0FBAGX/AEXAAP8RAAMD//8DAwAL/wCYAf8AwP8DAwAAAwP/pAD/J+j/AOj/1OgAAOjU/+gA/+jA/wAX"
    "/8DAAADQ0P8DAP/oMQD/iABMTP//TEwAjP8AEUD/AED/QYIAAI5B/00A/01IAP9IAIhU//9EiADo/wDo"
    "KwD/wADAwP//4OAA1P8AA4T/ADH/TEwAAExM/yEA/4xEAP9EAIZo//9IhgDU/wDUQP8AQP9NhgAAgk3/"
    "TQD/TVYA/1YAF1b//1YXAFb/AFYrAP/UAODg///g4ADU/wAr1P8AK//g4AAA4OD/KwD/1ET/ACr/zMwA"
    "AMzM/yMA/9QpAP/EAMzM///MzACU/wAj1P8A1P/o1AAA1Oj/1AD/1OgA/+gAqNT//9SoAOj/AOgOAP9g"
    "AHBw//9QUABw/wAGwP8AF//AwAAAwMD/AwD/6EAA/0AAkkH//2GiAHH/AHFg/wBg/1CoAACgUP/oAP/o"
    "UP8ADv9wcAAAYGD/CgD/cCsA/8AAwMD//8DAANT/AANQ/wBQ/2CQAACQYP/UAP/UQAD/QACiQf//UZIA"
    "cf8AcVb/AFb/VhcAABdW/1YA/1aQ/wAp/+DgAADg4P8LAP/UKgD/UADg4P//4OAA1P8ACysA/9QA4OD/"
    "/+DgANT/ACvU/wAr/+DgAADg4P8rAP/U1AD/1ABU6P//6FQA1P8A1IAA/4AAgEH//0CAAI7/AI6A/wCA"
    "/0CCAACCQP+yAP+yA/8AF/8DAwAAAwP/AwD/JysA/wsAAwP//wMDABP/AAPY/wAb/9TUAADU1P8bAP/Y"
    "1AD/1ADo1P//1OgA1P8A1IT/AIT/1KgAAKjU/9QA/9TU/wDU/9ToAADo1P/UAP/UkAD/kADoVP//1OgA"
    "1P8A1BcA/ycAGyf//ycbACf/ABcbAP/YANTU///U1ADY/wAbRP8ARP/UaAAAaNT/1AD/1NQA/9QA6NT/"
    "/9ToANT/ANRQAP9QAOiU///U6ADU/wDU1P8A1P/U6AAA6NT/1AD/1Cf/ABf/JxsAABsn/xcA/ycDAP9E"
    "AMDA///AwADg/wAmQP8AA//AwAAAwMD/GgD/2EAA/0AAQIL//4BAAE3/AE1A/wBA/4BBAABBgP9xAP9x"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA/////xf/AAf/J+QAAOQH/xcA/xcTAP8XAOQj//8n5AAX/wAD"
    "Rf8AQf9RWQAAQVn/QQD/RUEA/0UAQWX//1VBAEX/AEELAP8rANgL//9rxAAr/wADH/8AA/8jhAAAxGP/"
    "AwD/F9T/AOn/yMgAAOjo/+kA/9Ts/wDs/+gDAAAX/P/cAP/cTAD/TQAxjP//7DMATf8ATET/AIL/QUEA"
    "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"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAMQA/ycAAxf//xcXACf/AOQn/wDk/xcDAAAXF//kAP8n"
    "WQD/QQBJQf//QUEAQf8AWUH/AGX/QUEAAEFh/1kA/2ED/wDC/wsDAAADC//AAP8RxgD/AwADF///EwMA"
    "J/8AwOgA/+gASdT//9TpAOj/AOg/AP/oANDQ///Q0ADo/wAXjP8ANf9AQAAAQED/MQD/iE0A/00Agl3/"
    "/02OAM3/AM3I/wDI/1SIAACIVP/tAP/txP8AP//AwAAAwMD/KwD/wDkA/4wAQEH//0BAAIz/ADHU/wDU"
    "/2yGAACGaP/dAP/dTQD/TQCCXf//TY4Azf8AzVb/AFb/FBcAABYU/1YA/1bU/wAr/+DgAADg4P8rAP/U"
    "KwD/1ADg4P//4OAA1P8AKzsA/0QAAMD//8CAAMT/ACqE/wA5/0AAAABAQP8pAP/E1AD/1ACG6P//6NYA"
    "1P8A1Oj/AOj/1GgAAOhU/+gA/+hg/wAe/1BQAABQUP8OAP9gPwD/6ADQ0P//0NAA6P8AF1H/AFH/cYIA"
    "AIJx//0A//3oAP/oAKBU//9UqADp/wDpLgD/cABwcf//cHAAcP8ADsT/AD//wMAAAMDA/ysA/8DUAP/U"
    "AIJo//9olgDV/wDVUf8AUf9xggAAgnH//QD//VYA/xYAFBb//xYUAFb/AFYsAP+QACDg//+goADQ/wAp"
    "UP8ALv/gIAAAYOD/KgD/UNT/ACv/4OAAAODg/ysA/9QrAP/UAODg///g4ADU/wAr1P8A1P/olAAA1Kj/"
    "1AD/1I7/AI7/xZQAAJRJ//4A//6yAP+yAJRR//9BlgC+/wC+FwD/IwAjN///JzMAA/8ABwv/AAv/NyMA"
    "ACcz/wMA/wsTAP/YAMDU///U1ADY/wAb1P8A1P/U6AAA6NT/1AD/1NQA/9QAgNX//8SIANz/ANzUAP/U"
    "AOjU///U6ADU/wDUlP8AlP/UgAAAoND/9gD/9if/ABf/JxMAABMn/xcA/yfY/wAb/9TAAADU1P8bAP/Y"
    "1AD/1ABoxP//xGgA3P8A3NT/ANT/1OgAAOjU/9QA/9RU/wBU/9BoAABoxP/1AP/11AD/1ADo1P//1OgA"
    "1P8A1BcA/wcAGyf//yMbACf/AAfA/wCD/+DAAADA4P8DAP9EkwD/wADA1P//xMAA2P8AA03/AE3/ymgA"
    "AGjG//0A//1xAP9xAGii//+CaQB9/wB9F/8AF/8n5AAA5Cb/FwD/ExcA/xcA5Cf//wXgABf/ABdZ/wB9"
    "/0lBAAB5Qf9tAP95fQD/YQBlQf//YWUAcf8AdT8A/wMAwBX//xHYAAP/ACcD/wAX/wXgAADgFf83AP8D"
    "1P8AqP/o6AAA6Oj/qAD/1ED/AMD/wBcAAAPA/9AA/1DAAP9AABGI//+AEQBA/wBAQP8Ajv98fAAATEz/"
    "jgD/SagA/8QAaGj//2hoAET/AIjAAP9AAAvA///ACwBA/wDAQP8AQP+EMQAAIcD/wAD/QIQA/8gAVFT/"
    "/1RUAGj/AJRA/wCO/3x8AABMTP+OAP9JFwD/VgBWVv//FlYAVv8AF+AA/+AAK9T//8ArAOD/AODg/wDg"
    "/9QrAAArwP/AAP/AgP8AwP9EKgAAIkT/wAD/gMAA/0AAIcT//0QiAED/AMDo/wBU/9TUAADU1P9UAP/o"
    "qAD/1ADo6P//6OgA1P8AKNAA/1AADuD//0AOAFD/ANBA/wDA/8AXAAADwP/QAP9QogD/QQBxcf//cXEA"
    "YP8AmFD/AKj/eHgAAGho/6gA/9Bg/wBg/1AOAAAKQP9QAP9QwAD/QAALwP//wAsAQP8AwGD/ABT/dHQA"
    "AFRU/xQA/+iiAP9BAHFx//9xcQBg/wCYFv8AF/9WVgAAVlb/FwD/FqD/AOD/0CsAAAvQ/+AA/yDgAP9g"
    "AApQ//9QCwBg/wBg4AD/4AAr1P//wCsA4P8A4OD/AOD/1CsAACvA/8AA/8BUAP/oANTU///U1ADo/wAU"
    "igD/TQCKiv//iooAQf8AgkD/AIL/wsIAAIKC/4IA/3ED/wAL/wcXAAAHK/8LAP8DDwD/CwAjG///Gy8A"
    "A/8AC9T/ANT/2BsAABuY/9QA/8ToAP/UANTU///U1ADU/wDoRP8AiP/GxgAAxMT/yAD/VNT/AOj/1NQA"
    "ANTU/+gA/9SoAP9UANDQ///Q0ABQ/wCCCwD/JwAXJ///JxcAJ/8AG9QA/9QAG9j//1ALANT/ANSE/wBA"
    "/8XFAADExP/AAP+U6AD/1ADU1P//1NQA1P8A6EAA/5QA1NT//9TUAJD/AEDU/wDo/9TUAADU1P/oAP/U"
    "B/8AC/8nFwAAFyf/CwD/B/wA/8AAA1T//0QnAMD/ANjA/wDU/1ALAAALVP/cAP/ARQD/jgBFRf//RUUA"
    "gv8AQYD/AEH/wcEAAEFB/0EA/7IAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "J/8A5P8XFwAAFxf/5AD/J+QA/ycAFxf//xcXACf/AORZ/wBB/0FBAABBQf9ZAP9BRQD/QQBBQf//QUEA"
    "Zf8AYcgA/wsAAwP//wMDABH/AJAn/wDk/wMDAAADA/+AAP8B6P8A6P/U6AAA6NT/6AD/6Oj/ABf/wMAA"
    "ANDQ/wMA/8AxAP+MAExM//9MTACI/wARQP8AQP9BhgAAgkX/TQD/TWgA/2gAiFT//0SIAMj/AMgrAP/U"
    "AMDA///AwADA/wADjP8AMf9MTAAATEz/IQD/hFQA/1QAhkj//0iGAMT/AMRA/wBA/02CAACGSf9NAP9N"
    "VgD/VgAXVv//VhcAVv8AVisA/9QA4OD//+DgANT/ACvU/wAr/+DgAADg4P8rAP/U1P8AK//MzAAAzMz/"
    "IgD/RCsA/5QAzMz//8zMAMT/ACHU/wDU/+jUAADU6P/UAP/U6AD/6ACo1P//1KgA6P8A6A4A/3AAcHD/"
    "/3BwAGD/AAbo/wAX/9DQAADAwP8DAP/AcAD/cACSYf//UZIAQf8AQWD/AGD/UKgAAKhQ/+gA/+hw/wAO"
    "/2BgAABgYP8KAP9QKwD/1ADAwP//wMAAwP8AA1D/AFD/YJAAAJBg/9QA/9RwAP9wAKJB//9hogBB/wBB"
    "Vv8AVv9WFwAAF1b/VgD/VtT/ACv/4OAAAODg/wkA/5AqAP/UAODg///g4ABQ/wALKwD/1ADg4P//4OAA"
    "1P8AK9T/ACv/4OAAAODg/ysA/9TUAP/UAFTo///oVADU/wDUggD/ggCAQf//QIAAjP8AjID/AID/QIIA"
    "AIJA/7IA/7In/wAD/wMDAAADA/8XAP8DIwD/AwADA///AwMAG/8AC9j/ABv/1NQAANTU/xsA/9jUAP/U"
    "AOjU///U6ADU/wDUhP8AhP/UqAAAqNT/1AD/1NT/ANT/1OgAAOjU/9QA/9TQAP/QAOhU///U6ACU/wCU"
    "FwD/JwAbJ///JxsAJ/8AFxsA/9gA1NT//9TUANj/ABtE/wBE/9RoAABo1P/UAP/U1AD/1ADo1P//1OgA"
    "1P8A1NAA/9AA6JT//9ToAFT/AFTU/wDU/9ToAADo1P/UAP/UJ/8AF/8nGwAAGyf/FwD/JyMA/+AAwMD/"
    "/8DAAET/AAbY/wAb/8DAAADAwP8CAP9AQQD/QQBAgv//gEAATP8ATED/AED/gEEAAEGA/3EA/3H/////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////AAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////"
    "AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD/////"
    "/////wAAAAAAAAAA//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA"
    "//////////8AAAAAAAAAAP//////////AAAAAAAAAAD//////////wAAAAAAAAAA//////////8AAAAA"
    "AAAAAP//////////AAAAAIL/AIb/wMAAAMDA/6IA/46aAP+SAMDA//+AgACi/wCCI/8AC//AggAAgsD/"
    "EwD/CScA/xMAgkD//8CCAAX/AAMn/wAb/xcrAAArF/8bAP8n1P8Aqf/o1AAA1Oj/qQD/1KgA/5QA1Oj/"
    "/+jUAIT/AKCpAP/UANTo///o1ADU/wCpkP8AiP/o1AAA1Oj/qAD/lBsA/ysAGuT//+QaACv/ABsbAP8n"
    "ACsX//8XKwAn/wAbKQD/RADU6P//6NQAVP8ACdT/AKn/6NQAANTo/6kA/9RQ/wAp/+jUAADU6P8hAP9U"
    "qQD/1ADU6P//6NQA1P8AqSv/ABv/5BkAABnk/xsA/ysjAP8DAAMD//8DAwAb/wAHB/8AC/8DAwAAAwP/"
    "EwD/I0H/AEn/wMAAAMDA/1EA/01lAP9hAMDA///AwABR/wBBqQD/KwChE///K5kAK/8AqRf/AOj/1OgA"
    "AOjU/+gA/xfoAP8XAOjU///U6AAX/wDoyAD/FgDo1P//0OgAB/8ASBX/AIj/0OgAAOjQ/8gA/weV/wCV"
    "/1aVAACVVv+VAP+VogD/UQBBsv//slEAYf8AhiH/AKD/IhEAACES/6gA/ynIAP8XAODA///EwAAD/wDg"
    "Dv8ATP+QYAAAQJD/SAD/BhH/AAb/EmAAAFAi/xYA/xWiAP9RAHGC//+CYQBh/wCGK/8AxP/AwAAAwMj/"
    "0AD/A0wA/w4AUKD//6BQAAr/AERWAP8XAGIj//8jUgAX/wBWK/8Aqf8LiQAAiQv/qQD/K+AA/xcA6NT/"
    "/8ToABL/AKAX/wDg/8ToAADoxP9gAP8RF/8A6P/U6AAA6NT/6AD/F+gA/xcA6NT//9ToABf/AOiVAP+V"
    "AJVW//9WlQCV/wCVQf8Agv+OTQAASYr/mgD/TagA/wkAAQb//woJACn/AIgy/wCg/0SIAACoRP+wAP8S"
    "yAD/FwDI1P//0OgAA/8A4BIA/xUATAr//wZEAAX/ABZB/wCC/4JBAABFhv+aAP9NkAD/MgCESP//SIQA"
    "Iv8AsCv/AMT/6NQAANTg/9AA/wMX/wBW/wdKAABKB/9WAP8XyP8A4P8DAgAAggP/xAD/YNgA/8QAAgH/"
    "/wMCAFD/AMBBAP9JAEFB//9BQQBR/wBZQf8AZf9BQQAAQUH/QQD/ZeQA/+gAJxv//xsnAOj/AOTo/wDk"
    "/xsnAAAlG//kAP/o"
)


def sums(labels):
    row = [0]
    for x in labels:
        row += [s ^ x for s in row]
    return row


def flip(x):
    return ((x & 1365) << 1) | ((x & 2730) >> 1)


def encode(a, b):
    # Outer masks have adjacent mirror partners. The two central
    # letters are stored literally in every group.
    rows = [[] for _ in range(32)]
    for t, s in enumerate(b):
        rows[s].append(t)
    assert all(len(row) == 128 for row in rows)
    full = (1 << 128) - 1
    groups = bytearray()

    def put(g, center, i, bits):
        if bits:
            groups.extend(pack("<H2sB16s", g, center, i, bits.to_bytes(16, "little")))

    for center, weight, key in ((b"AA", 7, 14), (b"CC", 5, 14),
                                (b"AC", 6, 8), (b"AG", 6, 10),
                                (b"TC", 6, 12), (b"TG", 6, 14)):
        for g in range(F+1):
            if g.bit_count() == weight:
                put(g, center, a[g] ^ key, full)
    picked = base64.b64decode(PICKS, validate=True)
    assert len(picked) == 792*16 and a[F] == 0 and b[3] == 2
    assert int.from_bytes(picked, "little").bit_count() == 48056
    pos = 0
    for g in range(F+1):
        if g.bit_count() != 7:
            continue
        bits = int.from_bytes(picked[pos:pos+16], "little")
        pos += 16
        i = a[g] ^ 8
        shifted = {t ^ 3 for j, t in enumerate(rows[i]) if bits >> j & 1}
        other = sum(1 << j for j, t in enumerate(rows[i ^ 2]) if t in shifted)
        assert other.bit_count() == bits.bit_count()
        put(g, b"AT", i, bits)
        put(g, b"TA", i ^ 2, other)
        put(g ^ F, b"CG", i, bits)
        put(g ^ F, b"GC", i ^ 2, other)
    assert pos == len(picked)
    table = b"".join(pack("<128H", *r) for r in rows)
    return {k: base64.b64encode(v).decode("ascii")
            for k, v in (("rows", table), ("groups", groups))}


def check_list(data, a, b):
    def raw(k):
        return base64.b64decode(data[k], validate=True)
    rows = list(iter_unpack("<128H", raw("rows")))
    assert len(rows) == 32 and sorted(t for r in rows for t in r) == list(range(F+1))
    assert all(b[t] == i for i, row in enumerate(rows) for t in row)
    # Each half is a six-letter byte string. Verify the masks and
    # the complement map independently on all possible halves.
    left = (0, 2, 4, 6, 8, 10)
    right = (11, 9, 7, 5, 3, 1)
    def extract(positions):
        return [sum(((x >> p) & 1) << i for i, p in enumerate(positions))
                for x in range(F+1)]
    lo, hi = extract(left), extract(right)
    halves = []
    for g in range(64):
        for t in range(64):
            h = bytes(LETTERS[2*(g >> j & 1) + (t >> j & 1)] for j in range(6))
            assert sum((c in b"CG") << j for j, c in enumerate(h)) == g
            assert sum((c in b"TG") << j for j, c in enumerate(h)) == t
            halves.append(h)
    assert len(set(halves)) == 4096 and set(LETTERS) == set(b"ACGT")
    rc_low = [flip(t) ^ F for t in range(F+1)]
    outer_self = [t ^ rc_low[t] for t in range(F+1)]
    # Distinct (center,g,row) groups have disjoint words. Within a
    # group the row is injective, as is its reverse complement.
    seen = set()
    keys = {}
    partial = {}
    own = [0]*(N+1)
    for g, c, i, flags in iter_unpack("<H2sB16s", raw("groups")):
        bits = int.from_bytes(flags, "little")
        assert g <= F and i < 32 and bits and set(c) <= set(LETTERS)
        h, e = flip(g), c.translate(COMP)[::-1]
        j = b[rc_low[rows[i][0]]]
        for mask, center, row in ((g, c, i), (h, e, j)):
            tag = (mask, center, row)
            assert tag not in seen
            seen.add(tag)
            key = a[mask] ^ row
            assert 8 <= key < 16
            keys.setdefault(center, set()).add(key)
        u, dc = g ^ h, (c[0] != e[0]) + (c[1] != e[1])
        x, y = lo[g] << 6, hi[g] << 6
        p, q = lo[h] << 6, hi[h] << 6
        if c == e:
            store = partial.setdefault(c, set())
        for k, t in enumerate(rows[i]):
            if not (bits >> k & 1):
                continue
            v = rc_low[t]
            assert b[v] == j
            word = halves[x + lo[t]] + c + halves[y + hi[t]]
            mate = halves[p + lo[v]] + e + halves[q + hi[v]]
            assert mate == word.translate(COMP)[::-1]
            assert len(word) == len(mate) == 14
            assert not word.translate(None, LETTERS) and not mate.translate(None, LETTERS)
            assert word.count(b"C") + word.count(b"G") == 7
            assert mate.count(b"C") + mate.count(b"G") == 7
            d = (u | outer_self[t]).bit_count() + dc
            assert D <= d <= N and d % 2 == 0
            own[d] += 1
            if c == e:
                store.add((g << 12) | t)
                store.add((h << 12) | v)
    assert sum(own) == M and own[D+1] > 0
    assert len(keys) == 16 and len(partial) == 4
    assert all(len(s) == 2*48056 for s in partial.values())
    return own, keys, partial


def check_pairs(a, b, keys, partial):
    # Every outer displacement of distance at most two, including
    # zero. Each changed position toggles one or both of the bits.
    steps = [0] + [k << i for i in range(12) for k in (1, 4096, 4097)]
    small = {x ^ y for x in steps for y in steps}
    assert len(small) == 1 + 12*3 + comb(12, 2)*9
    bins = {}
    for z in small:
        u, v = divmod(z, 4096)
        bins.setdefault((u | v).bit_count(), []).append((z, a[u] ^ b[v]))
    checks = 0
    for c, kc in keys.items():
        for e, ke in keys.items():
            dc = (c[0] != e[0]) + (c[1] != e[1])
            diffs = {x ^ y for x in kc for y in ke}
            for d in range(D-dc):
                for z, delta in bins[d]:
                    if delta not in diffs or (not z and c == e):
                        continue
                    # A change of GC count fixes the parity of |u|.
                    if ((z >> 12).bit_count() + sum(x in b"CG" for x in c+e)) % 2:
                        continue
                    if (z >> 12).bit_count() < abs(sum(x in b"CG" for x in c)
                                                    - sum(x in b"CG" for x in e)):
                        continue
                    assert c == e and c in partial, (c, e, z, delta)
                    words = partial[c]
                    assert all((w ^ z) not in words for w in words)
                    checks += 1
    assert checks == 4*14
    # An attained distance three in a full center group.
    v = next(t for t in range(1, F+1) if b[t] == 0 and t.bit_count() == 3)
    assert v and keys[b"AA"] == {14}


COEFF = {
    (0, 0, 2): 201654773140284702720,
    (0, 0, 4): 1334454718908557312,
    (0, 0, 5): 540881285950863296,
    (0, 0, 6): 88256955926974768,
    (1, 0, 0): 819635268155514378587326966916972544,
    (1, 0, 1): 181547349457082066107764749948157952,
    (1, 0, 2): 24738053193194682592825275387478016,
    (1, 0, 3): 2905405396307284304632100327260160,
    (1, 0, 4): 358643288906095215569329136336896,
    (1, 0, 5): 57361482680049278039625960521728,
    (1, 0, 6): 16484725162725137059881731227648,
    (1, 1, 0): 1086368974271325630606782252089081856,
    (1, 1, 1): 248316250256038335500206968110317568,
    (1, 1, 2): 35075401378607215247393061181849600,
    (1, 1, 3): 4300502935133937830305700593532928,
    (1, 1, 4): 562893054336906172396446733565952,
    (1, 1, 5): 99712483911109024632409396609024,
    (1, 1, 6): 32701406013858330999076616667136,
    (2, 0, 0): 1960095959392619922398376154449838080,
    (2, 0, 1): 440021541904475275619149982954684416,
    (2, 0, 2): 60002937532431080367299339571167232,
    (2, 0, 3): 6844779540736763699426350916960256,
    (2, 0, 4): 763926288028664125990359164518400,
    (2, 0, 5): 91671154563443658286515185778688,
    (2, 1, 0): 4181257331207148242064913404090384384,
    (2, 1, 1): 994902508091332343241720106156294144,
    (2, 1, 2): 147085563364099723283200938388488192,
    (2, 1, 3): 19009702577891944224283065887752192,
    (2, 1, 4): 2675082229658284701505246216585216,
    (2, 1, 5): 571470472307779753428901691392000,
    (2, 2, 0): 3319460754718057035095717931835719680,
    (2, 2, 1): 796670581132344254717977724471738368,
    (2, 2, 2): 116181126415134822269542219917557760,
    (2, 2, 3): 13831086477992313215725791944376320,
    (2, 2, 4): 1383108647799231321572579194437632,
    (3, 0, 0): 4721915378867461359920487335448281088,
    (3, 0, 1): 1165320207866672335021151388233105408,
    (3, 0, 2): 180640422466065742148084896618250240,
    (3, 0, 3): 24895955660387810160215004077359104,
    (3, 0, 4): 3908086062967610332315858705055744,
    (3, 1, 0): 7781433583153107031817185254816350208,
    (3, 1, 1): 1962727667179268752502887375987277824,
    (3, 1, 2): 310716965993968858502328466341363712,
    (3, 1, 3): 43423178477418208225574802419613696,
    (3, 1, 4): 6754716652042887039124287629819904,
    (3, 2, 0): 11347923975431731447544465443335962624,
    (3, 2, 1): 2899510370865435804065366718680137728,
    (3, 2, 2): 456811837582437961899447293587750912,
    (3, 2, 3): 59441506537977185505702050313273344,
    (3, 2, 4): 6079244986838863391865767980957696,
    (3, 3, 0): 8337250267664131877075082344394653696,
    (3, 3, 1): 2188528195261851234559270712967692288,
    (3, 3, 2): 347385427819342492964617741314031616,
    (3, 3, 3): 40528299912257140073147997897097216,
    (3, 3, 4): 102365548999460175872,
    (4, 0, 0): 9921327818520388642854390365392207872,
    (4, 0, 1): 2515070497412029203779468149817081856,
    (4, 0, 2): 364754699210309252367315968930611200,
    (4, 0, 3): 11579514260646887435679666419007488,
    (4, 1, 0): 14729142139540213374639140938702651392,
    (4, 1, 1): 3921595496271721099426484147544129536,
    (4, 1, 2): 634557381483338605281525280146456576,
    (4, 1, 3): 63301344624859473631451908407296000,
    (4, 2, 0): 18550381845552817211523490436853268480,
    (4, 2, 1): 4809358256254457200864295637401731072,
    (4, 2, 2): 687051179464922752414233127553073152,
    (4, 3, 0): 25011750802992610498900217602041184256,
    (4, 3, 1): 6669800214131374920447364059300364288,
    (4, 3, 2): 972679197894158301460747763167789056,
    (4, 4, 0): 17508225562094963353384858967210983424,
    (4, 4, 1): 4863395989470823678425403365296963584,
    (4, 4, 2): 729509398420624112544830345564913664,
    (5, 0, 0): 24965432745948549257220194353996103680,
    (5, 0, 1): 6623482157088663094989820812375097344,
    (5, 0, 2): 382123970601384257264238724196073472,
    (5, 1, 0): 29597238450208468958912874942688133120,
    (5, 1, 1): 7808452449761503662533183790857060352,
    (5, 1, 2): 409142837209444640729261682529927168,
    (5, 2, 0): 33163728842486676625798041885017636864,
    (5, 2, 1): 8290932210621701032423269841359601664,
    (5, 3, 0): 38907167915766551648471363965213999104,
    (5, 3, 1): 9726791978941603674960840186375700480,
    (5, 4, 0): 47272209017656685340601387964111519744,
    (5, 4, 1): 12061222053887534485855212973668171776,
    (5, 4, 2): 243169799473407238423202148468654080,
    (5, 5, 0): 29180375936825083741546906281138192384,
    (5, 5, 1): 7295093984206233156454863613122838528,
    (6, 0, 0): 58360751873649308012393930286847492096,
    (6, 1, 0): 61695651980716266969793124968471461888,
    (6, 1, 1): 3334900107065425959179693123046473728,
    (6, 2, 0): 64196827061014642103730960383233490944,
    (6, 2, 1): 5836075187365141654902853158343540736,
    (6, 3, 0): 65364042098487521916285644764560228352,
    (6, 3, 1): 7003290224837391031532074442034249728,
    (6, 4, 0): 93377202997839640842681175010757836800,
    (6, 4, 1): 35016451124190696452506425686591799296,
    (6, 5, 0): 87541127810472276133756510966929948672,
    (6, 5, 1): 29180375936824786232458485493489729536,
    (6, 6, 0): 93377202997840623094909611896962285568,
    (6, 6, 1): 64196827061016559384523005459190251520,
    (7, 1, 0): 1701897713609758665080832,
    (7, 3, 0): 35016451124190786177469600209850859520,
    (7, 4, 0): 87541127810472710591472934974289608704,
    (7, 5, 0): 116721503747300769423904049131912429568,
    (7, 6, 0): 180918330808311765860710234149040947200,
    (7, 7, 0): 81705052623110408259417907190130802688,
    (4, 4, 0, 0): 3943529865430391244980224,
    (5, 1, 2, 0): 2103074784113750209200128,
    (5, 2, 1, 0): 41500979110146423785593779763831373824,
}
LIMIT = 3095642


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2


def upper_bound():
    m = LIMIT
    assert m % 2 == 0 and m == 3095642 and len(COEFF) == 109
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int for i in idx)
        assert type(c) is int and c > 0 and 0 <= b <= a <= W
        if len(tail) == 1:
            assert 0 <= tail[0] <= W-a and sum(idx) > 0
        else:
            p, q = tail
            assert 0 <= p <= W-a and 0 <= q <= W-b
            floor += 2*c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 197
    assert diag == 3095641033784380694024319098599972857200640
    assert max(values) == 1476962800538616723828391936
    assert floor - cap == 2976905923764787589878854668700281503940608
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    assert (N, D, W, M) == (14, 3, 7, 868064) and M > 768768 > 430080
    a = sums(x for x, y in EDGES)
    b = sums(x ^ y for x, y in EDGES)
    data = encode(a, b)
    own, keys, partial = check_list(data, a, b)
    check_pairs(a, b, keys, partial)
    upper = upper_bound()
    assert upper == 1547820
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "upper_bound": upper, "words": data,
                         "self_distances": own}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
