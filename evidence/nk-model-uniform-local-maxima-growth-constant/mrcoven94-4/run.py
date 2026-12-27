"""Adjacent NK, K=1. Gaussian full enclosure followed by uniform JSON."""
if not __debug__:
    raise SystemExit(1)

import json
from math import isqrt, lcm

BITS = 54600
S = 1 << BITS
PLACES = 16384
# Untrusted Newton proposal for S / lambda. Checked from scratch below.
Z = int(
    "1c0868161ceda825c2f788848d6abcb195003e3df69ebf39f8ac11924a20663446b40ab24c1c2eebf88d"
    "ae7e594d3eff11bc58e095ed33760f063b2186d1e02901d5e723cba9de627da7a47b0becd2cefa35374a"
    "5cb765fcb55f14d661633670013f82708ef435ec3b4ed27258d20cd7d0a4936aedb826b1823a25a1e25d"
    "1d7cad5883614d0902a0ba24d41d087c8815d738ebadf5e27156094f00e3a445e3065cd071bbfb02cc20"
    "c77d54b805192d396f7aef3d07e5f5a5b4ffa34b06bdf95b87ae9335b726e4b81a318832b5ecc05b1333"
    "e17b61626cebee01f1343bf4452a9e7c870d83ccf75c96a3349bb3414b4e2a87f2de153407d1b8858544"
    "447e279ee56260c4af8065fdbae018c948c99fafea30b2b0f64955886e11609626874fb9fd0e98803f29"
    "1135f59a6e9b8befa7f2dc044b556dd9004f4f9bf46776aa4239d085350ddf0e4f0905ff7f9418d5a8ad"
    "acadcd9a71553609534d1724cbb91aa584b1e1c95532321bac290d7b285dacbccf48ddd6e6bc03232a3f"
    "8e37639bdc71c7fbff3fcd5e87b10f4c6a5ba2803c21c40d7064b611fa2025ea50e9f791aab7ea005ff9"
    "2abb3bfb606ae35f3ceb336fea25559582a69bc1af99c548c6ec55773f38b3e3ca1ff8368886755e45d5"
    "dcdf3ae8ba96ccef96dc4b1923d1d350069a84abd6c0857a5dd51d7380a5c2760d2d2a4af1164a194fd3"
    "4f7e2f9dea8436fe2625d7400c16992b85e3611928a2ea9ff817a6b818ddfe9b97db8d367604952a7532"
    "18852b7dbfc00635fffcdda3db9487520b2a1985c360aaaf98918a38a470acdadeac3fb38fe5e1efbd8d"
    "0fbcec2973dc1604dea3c8167ae536c12ea913e3edffd5eac23620f52fd08d978c360923aeeaf1b92e30"
    "243542fd5f6bd8bfc4abf48b4a05e0f52a50fd1918ec0b38fda3d77e7a40bb2d83886a40904b2b51929d"
    "164c9fdaff89f9c7b0e96bc1b448f43c7905df6407924fe639353a94f9a835d66378c3ac9148054b7c48"
    "9278521675e3b949fb94ce733e6010ac807c53f2568c8ca6d5b65dbcdcb31af9e13a6f00baa159f25c21"
    "7bcc152a1d6e9dbc06d4785c8d1449dec00dc960a00e87ef3f039025b3c9daac1f76654a1b46d2366c1f"
    "9bfcdbecb75c050148a1f55c54bd68faa11f2973bcd59384b174de070a1cc570196cf6cd318ddba8ee54"
    "6ea55beb83ba5513725dceb6b2240ba2c315cbfe63731094f1b802d1541b5935bf97a38d0644dac10dd0"
    "faa5e3db429bbcb9f9370bff1972d14813686f0383986d3612d723c2f22dc7c56932df3eb03fd9864c26"
    "5609b4c7335dfcabbeea4721fd8b593c6089468e64075a3ed9088581d468b2e3cfc3dea545b7a73a8779"
    "a0a5d0dc3848b38cae3ebf5dafa34a3911f6855c0cbc9cb1218de458386486536c18440a47d98b750657"
    "bfa6d9151d1ace7867ac95c76c8e6ce9df0ae3a742de359ff66cb07b2df088235e96736638dfed66eb1c"
    "abb5ea9b84ebb016dfb4fa6acc4f6dd5abe981fb72caccfbb256846d1d966bd1b6810fbb1718d262f0db"
    "4936687fa018e94eaeb43c3349c377c87bf075dfa11dd72f1636b20cfe1121e39a988d41bed909c5c4b5"
    "b61c7eb6854e569a8e6828239d4076b399fd06aadf8e7ae7e5896000180a705ce3f6c6c3a84307ff3594"
    "2197c85a455b701e43fff476e7f3398686c0e60c8aaf89ccbe3e9b15ec7da7211497307f7bdc34dae620"
    "c617eedce69123190479bf8156df780ccf12abc4c045949e97da083b31102df9d4f634e393095aa14959"
    "849d5c28dca5c3f7f2c4b50dcaecb05e70c9b729601b38faf4ff6003f68ddfca5f849750171d160978bc"
    "f949c2e609931e2fd67f21405a06931f634b0c0909dc58ef013ac85827f663826ce03acdf860425c4410"
    "fa42399fad038bc3d4f4e411669b327d5e8946e00ada8d968376a55bfba931474c4d6d39ab67336bb00c"
    "7c3fe2f97dd073747022b0272611c3bd49c694fe91ed2228361957c056cdc435275b9ce53a07c314ea43"
    "a31d95614e440558448c9709ceb0845e58d2860bbe68d78463c6ec6dacfa8b277ccc88a08654daa7a403"
    "ca44ab5ee6d90cfe75cbb4fee1f246b3dc979114fa9da826f078baf7e04d703c2998f51bd4b24764679e"
    "dbed23a42bfdda92ef94664ef094b3b3934a24639538488849f2d55c88a5f8e480c6d624fcafda70dde5"
    "1ff75a455a1c63c3a27cfaca798b6615ac14b77d66f06103d64772baccabcc63c9ca9f6ae13b971fbadf"
    "7304e04a3b2681becd3997309c12718f2f3ef9e4ddd35448bffa964c1c98e67a60b913a649794e1c1914"
    "0135b747ee6108ce5d7807e96e5f11d67ad903c6d884cf174d02b91f19e6c94d886c575e4a63dc35dd19"
    "083241e2f41a30fc58815df80545f0ddd7c7d07fcc62dc2213140fc34b2a0bc9a1fc498e1400fdc9e404"
    "0b7f500874ca763ab05c0782ab1d44f56778aea4424d5b07352abb2b8ecd495cd194083ed6974a93cf31"
    "7d84ad7c89ba2976aa937db06cbd42cd442a82f1d87fdff520813a88044c81fa006e5d53a53a7808a981"
    "6c1dfc1f9559ffb45a72fe6b3cf7b9567b3f39a0bce74cc3f9b4f5a754b6a470967b0207e88840c1b62b"
    "8dea81c1c2c04298b747ab6866ed5f140e178db383676594bc03a50bcda414324fe41dbc26c633d02179"
    "cafb1dc68ad3e05ad9aeb2153a57b21401953b241ab1ef55dcac7e25cf72bad012f1f62ff9108129b17c"
    "d3b7010071b383f6a629d8d2ad4e53f78981a0db425627904d0d2a38e18a4f02f5b0096e3ba99660a0ce"
    "246907d6792d8815512453b1c4187cbb5725ecf05743e82e8fcf0c9af3adbdf0ba16afe7616b2fa5123f"
    "2938b75d2802e6ea5b7a717e66fbc97d3c1012956c7c61935b524ced5ec9be521f594f4ec7a7d7cf21d0"
    "432dfd13a3537c6fa167950fd009f3a7f93f4c2c0650867c07f72e9d97731f18b3bb710125a46899d635"
    "f9cddc3e3aab7c1c516a32696ce55b34017bf4224f2c0532a17d5b4a7a46eaf71b2364edadd344950593"
    "0c6a0609fedcd027ac36cf6e3db7518f37022ccb94844a611aa6a0fabf809c97f529cf1db83d47a76b7c"
    "0314fa4bc9261296f703ff3a8e4c5ac23c32171606b0a2dd1ae3860545219b27c5a2233e3d096197b83c"
    "38a69e8cb5ee99888813f150f059d8fb11cd4a8e8d825b1dd390875abb58356f3ddc1532f8d1237313ba"
    "e1e62162fbd37281803bfaac0461faffcd6f8506ad28a388972ef28e16b802fff66c55f3c7c748bbd676"
    "fef26d85648d784ac3f18eee3ba424b509f98bbf5c3c26529c3414e633e8584ba4be73b70f8c35161dcd"
    "ff039210e1946132b7bb8ad3335228a23906faebbf4f7ced40210d0460cba1e03a11cce232f92469b2cf"
    "f7e1587d4dc12f7c09f984a4fc1e65de55f960dae85c8dd3c15cffde339fd90cd9b443d95eb5ceea79ce"
    "4a48a5ed42abbeb3bca0e91adae466ee5eff95038aaca28ef7886f093fea770e6a1d4b3c98586f9949ca"
    "9eb540b569d673db819a95803a3577f91b6e26007a65ef2d941eecb463ee3b28656ae56444aea9b543af"
    "fa068b84ec8ee54e3a018648e05533cf8d3463c65f48cf824cae9dcb1eff31acc954c837aa81be216e3d"
    "4127d26bb2e556e338c0ae58d5dda6b7796af1d17fe32669b6b709fe76cd043d57fc4ce4cdc9c22be176"
    "977789490fb7777726a8b85bf77686d90df169ae66c1ae190a5284b048110f45f47453fd3a74cdb189a3"
    "2e70c5a657b74d17eaa77a94952a983b5aa917b505d6452c040b28336ba198f008d102dc22cffb5da969"
    "4d4ff1b6d5956d868e33109f548400f5af96bec5fb88b1b45fa8d981ae79d4634e66b337971cc5d57c13"
    "6d1411d0684905bb7c8b3d1ce0aea772ed2cabb8fcb093c74ab905478dc8a138262e076c5174f63fe27e"
    "5f285a193afbbe244fc79e0f6cb1f69221eb4a928f6c6b9699ebb5401a2362d4db020b58d6d8f21b4f07"
    "e6cb5111239ef2eb6fbc54974500f8fa3a6cf4a68b695a0c6ae5e2bdad56b1458e8de99b07b32009625e"
    "493b9f1bae836970aa5fa30df391b04ab8767c361e605b6dba2ed69bae8dd3025217fec7d2a034ad3e80"
    "309561ffdaf5df3fb46f472451944de0901b434397752a3cfdb5d95e8307c2adf9f176105569f1f86f92"
    "a963e25f84dd72c2bcce20ff7c42f623fbf6aa2698dde057cc01f7cda3dd55b3b9c5de137d341bc66c20"
    "05e11a044d8e3b4b5189316366036c6b1b6e18e9e45dd925ce86fbec3fb9b7373283615f35554b9ceeab"
    "6b0f7674d01a0bac1bc871c889847e830e5c318f66aae30ffa7adb0eab32846a72016405da681871ea56"
    "ba6df2860ec7731c4ce2e0973456cda0f03198a3132ed06d8c44d723019fa1d15da0c0d31f11fb51dce0"
    "4797649b91506f2ee5143b1bd6fd46fe85236e4405644d410d1f5f255c9491395c7c7ec6291d913bed27"
    "1c1d18e89bb12bdd2db4d9074be8b787b7361cb1253f58614f6e31ab069ab0e9a73918c336b16b034951"
    "48c97d7783c27b6daaad6e7b61bf95414f1e889038aa7776393270b886ee3ac83913cb92e4e9b98fe49e"
    "e7046f5a71e1ef3ae754f2ca7bb9bf47d1c3e6549351aab10b85b90be91b61ec59026474efc706143539"
    "d5d64af1b50f72d11e7adbf3dde710c27ac4edfd4979967efeb68edf5a8d7043cc95300b0542294a629c"
    "fcb06f6c6a091482bc3989b2dedb18a9652507d269534bd82eaecde91b3a47de7ee3d3a2bda6b213cfd1"
    "70573ba622c47c29da95395d8ba44a812f7025b0881bfee06ec6271c10e15c7c289eb67c16dd1e7b021e"
    "cbdfa4e0259baa5da00207f35b49b1e4af3056a11d7abb91a79e179187e2f9858efcc191a5c6cad60363"
    "9feb53f6715b23b123c5ea1e6664e099222c10ee99972c68f47914935f9c7d88a0a4e23f17c635455161"
    "de80b00e1e14c0bc138d50caa878daff4fcc8fc8cb7e3fc4b34650427fdbf2e68077863f765be2d306d5"
    "02be87645cd6140083339e29f619abd0b38e73e406d056f5dcff4e1d8c72486a6a145ec693ed7f9b64f7"
    "08087c644be01fc05340df439b65b532127c8de91e0bda46684af01180d7762e9d85fd4c6c55695e2295"
    "02b515749c7cc98cdeedfae2c7b62e0e11cfa86cbaeada3920c73c2072c43e48fb383621c04293418346"
    "6efa3e83da6025d1d0fb2bb71c90cec3f45aa9b1b006788598954fc72917159a68ca6a24f01e33312b75"
    "b9ba1c68d51890b9905253df37433c8377c5e4fe3fb4c6ccc064cfabcc9c320f533e35c54f40cf91e820"
    "8fd262991071198441d650beb25c91506bccd4463c97ae5a8f878a128dec1851298e09323e07f750dfaa"
    "b8d5c6f02407a39f61fc7e6a7af70c8b3d5286f1aec67c82f735767d9fd4e3da42e16617d8be64f126d7"
    "45b649c7baf6128241b8524f8cb092e202c12c009b2c2bea2c305dc00e3b7aac9742767af62e0c4525ee"
    "7b3ac20e58bea68c5f76c3bb82fd02e5dd3456770c4752cd91be974452c037b2cd20c27db2c46e09d002"
    "b654cc4d49059549559482bd7ae3d08344159fa3bc023fc2960ec351cac0f995ca4a9dbb2cd1fa26932a"
    "365a72329a521d59323af450a62b44f457965958cc68e116d014819970a0cd2172e1e42e031fbb9aeaed"
    "c4c7eff1ec1e143dfdcb3844ee6186b7a2a364b1460beb17d84b06ebf67b26d9def2693c059badb164d8"
    "f269b93a501496c971ac21268cf09c3f0e0be890cc3382f07101ccd4648d5b791869143b4946dbf5266f"
    "fd89c2a82d01c1c5c4a5a8f309c29dcfbb37bd5698b47297c550aaf79e2e885e03a9e5e2a4b1ada08ea3"
    "fd157126c02dd0e580e9edd67448d08b81a4bf83c52d521999f8c2b921f899792ecc08013c2c8b082c26"
    "c0d387a5a30f03ef9905448ef61228a403913ba78d718581fefa82afd7a1d8e059bde98c73881ec0ea00"
    "9e332841044d57ef12e4730b0735e979208835f1b3773ce02e35a2e0d132406657118b3e0eaff369e499"
    "9d6076dd9f303f55347a8352580cb7bccb6546d633836dbeb8e87dad6d83252c729b6c40f674843874c7"
    "12601648b558a2bf302190c471c219f1837b3f31fc35510992fe7b2fc9b46e9188de438d85c7f90750ab"
    "302fe57084a59e72b079944d54629c8da767942dfb55a711d382fa41edc61d71eff2c4ba6a816dfbc79e"
    "490ed882f07051b01d44feadd914abbe937318bfb3df98f881698f7eaadedcc02b5ddd46b41775af424c"
    "1f34750311219b4f783cfc86cd1dff1153129eef0d2965ee509060280c821a54452c587269fe5a0228ae"
    "7760ff6c501fba44de058503607dfd7589410a514f2cd70bb0512f4625a2dabdb9fab8587ca93288f58e"
    "882382c6528a97dd02869dbdfee5add118108d0ada024e2ca09b8fc78dca13d147cea4843270e9606a1e"
    "4ca43e702618574375087db1c606d5a57fa68cd2af58f7cff48009944254846baf93462852e909c96f49"
    "236708218ae036ead2ec3f70640abfbf92cb066680a4525edd61dc576c56aae4705f804a4c0bb7534adf"
    "176f99d6e17cb9143cb25c856ab0ac2eac3f79caf96b9b1a3bb1c100d7f5c66c490ec3c4bb45509d0366"
    "25ea33d9614ba9d2d4fd684f2041ae7c2a0fc0bd51ed48e03c5797dbbbe51229301751aa32926705a018"
    "0410ef3fb748596cd5dbebf0effdc75ee70c007a2251c672de7c20be975355120aa50c49f4e0941c90f8"
    "c9fd9b150889fe2e5b3e2960c54625b7aea54d20381b3ba984c2ca9e0eac85c2dd39dffbae7406fa0919"
    "e0d0db35923cf2aefca6f21ece5a9b8c2e03f3c1fa08df33ef34fb401fe0f2c252f508724aedd956ca50"
    "092c3c70544df74f4c2bba6f2ac756f5f99544bad046758194af5ad884e8aab19a82aa00f8e26feaaf23"
    "61261a00c4d4b3222fc7b83ce0a49f7e4c54436ebe4fb8171e1a6b0f15ecad330042b2afa90d26f3fc3b"
    "8fe977a9a2c1cd3d560f6d62c27e7cb1cba68aa5e3e36b7dd8a97cf5c2316cac1942cc2e57be274d7b53"
    "436d1d1a89815b0133c30529789732c00f3d7fafbc8851d3e07bec72ca034fa45a94c8a27aafe84b0ac8"
    "58818c195915655ccb68356011983aa63692d37aa70e80fc331968026c02a188ba1882ce2f0a8f5a9e31"
    "7c21564399047c2390a4b55083832039a911902fe69d469e3b03e84f580248a3d84b97816b2703a4c408"
    "4dbc881a68ea349d91407838fd16292df44029984a3de68e5d1cc008a2ef60f80f977c152fc275d73a34"
    "5a741922f77122b9eb0065e9338259b00128b89d63ff03f5395dba3eae527dbab24e7377f1278894708c"
    "943884df12dbc17e6c3be1b863ef73aa044fc72de7a502542a4d5b4a9e37d56ddab84685be674220a1f5"
    "39d482e341bd953ef58a317104f7ddeedbb5a5a5710b64217eb161ec3864a6e460a2e5d8286f2655372b"
    "f517285ea38505758d63a0b510cdc78626a0f03665441cdf81e3925cf1fb26cd7fc2b027744997d46d14"
    "0a873139358677c55311b08a46ff8268174428d15be034216ae49ac1598f3b11d92eaa434fa9208941e8"
    "0d04be7836534dd249b5c71c5853aefff7d2b8e0e3a4d48816e26fc834e1fb91a8d07dc456547d27e534"
    "677c74c5a0b3b6d3420d68b90e2e176ebc87536d2f38431d95b671569ec6829729572dddd67744b2b487"
    "4e84ce8a16ddd7cd2ed64489babb7512828656dcae633ea18706da9e8c93729f3e281fd70f663dbdd9cd"
    "d72d2472ee7014f8745885d39a09f2ac5d9d878370eb975cb3e03493335587584fc9e10aceda1f2e9840"
    "8cd4ff067c9514ce959bb3ba092058564148c62ca07e83a295b80c71a148ae19472a9ca48c45e1269c61"
    "dabec7eaaf3a262edb16bbe973d2bfdab12920d64776989614266382d22a9f78ffadfb3007477d8a5b0c"
    "7a086106f87727802623c3b8a84523f6c467046f60cf62e8f56221aca6bfeb87f46a6987215c8c3a3cbe"
    "fa37d31e8437d4edd6af671751f99721e3f1dfaa1adb24f092d6e618ac0ecaa1c91415c9b95336b6d4d2"
    "67813b76bba6dae7fc58bbd63b42f985f97b454835699e028ce0c1bd71d49c7b2a9f1983de8e7c2d8f29"
    "fc0f130d3fad34a1c48b238de72fd8f59ff9bf99d3786616143d47b478b0141f707d9a5137fd716c447d"
    "5c3fc5611f0cd21b665e45b1baaed3a5ef8ef7dc1d81e5ef12a9bddedebde1a873c2e5754e2de5a71534"
    "1771aef3ca0d4a6e9755ee218174d4aba4c132127f669b87a436e3e85dfc9d69d43814d9cfb933cf2f61"
    "7c1f57c5fc22cdf16f89486a12f86cc8f9326bbf60d6a21688d6437362cadec8e98d5c6965666504d173"
    "deb84bb8ebb2052c6c856cbf92fc08eac793c21b6a3bd7f976e98b915a31e5d88dc1abe0bc400dc72957"
    "8e59b718abb722fa09a5ee197034ef446ca34373eb5c1ce3a18fc4c1473fb906da43322854701775bfec"
    "f2c956581d99a5e48113e4b839c84e6be52453ce9360713b37e44b4db6615df4e0bddaa6f6e3d4fe06fc"
    "0e2a61c2d5a036b60e119bbd6d8e6478b6d2c9a82d854f2ca945ba01e2c985a6b5c90475fb88936582af"
    "20c2a6f60c9bea0d0ee35795b3f28584e7bdfae42399637c79b0bc2a7a649e1cbc7db8f11bb7000a43cf"
    "8733f249b508e859623ef2de76c314c05f3cc77ae1b17206718bd00f8b9b39279b586ebb46c432e80aa5"
    "4f75e159100637c8fe644fd14880a10dac299a679fbdcce3d3276ac6409858ab12586c7f9fede718217e"
    "2f8f467106346c917d86cbe9aceaf8c2ec245b1cf8da208cb8260ac683f9926f204949fc63094d526464"
    "254190e04017e6ddb2ecdfb7dd07ac1b031de199ce2b817a47d8c4e0b7bed25ba85c0dc6eeaf5a051a16"
    "788074f8c42097ae0b29daf1a820c6377f038ba70a8affa98fc7b921799554deab22b066c92ad0a2a755"
    "7ba2be76f9f690e34107988419026bbfed86fc5c45c834eb0e4015d58d89d49106a0bd69354537b56c63"
    "90728b563aca4e37dc074443c1d2ddcde0e379fbbab96451ed0fc05eb166dd45286ed745ff4b82f74543"
    "d07bd244800e11ba6391fa67433cd1cc901bc762c93fb63a8ca8a22d8065f14a6fe5a8b7960d66c95b0f"
    "718dec1f0c60e4e1d1869c8fda994889237f6af87d9c2a7140be37ae8cb5b9be5d92ef75e19c8c414f3c"
    "11c2860199fc550264e7cbc3feaf39f82307526ac296ed74758bf5a83e026a02798d327e4e428893aa45"
    "582f032d2d7d297e62279dae10fb7b7520959f24b728db2bf72320cd3e5de2307d84f09bfe875766c809"
    "cbd582de00e89e08a25f16c315dd015136183961331e57d8d67cdd5948db89e0e94529465e3f7d3d7d2c"
    "e49da8188dac7983fe5a146a25489e65b1e375b4473bef9266126ccd03eabfe7dd5ea5781077ce1513bb"
    "f8d17e6ee0393935c238b39d406295d059e4889fe9d9921a36fe2ef48ce13d2c0af1bfb1cd68854c7ba5"
    "fe23089d8fdbc5e0484ad930e692d2b1d0c2e44975f8e9afa6f55ffce80041290d2a4a8557d7c7fbdd4c"
    "5572797c3702c2b9a59e5c88d988ec2c0bcb37a47c5b9d51c975af19904af0cee856b151744e3931d312"
    "8860f19091c1177bb1b0a11e7521e9ba3f7dcc7b5385d970525966774d7516207614ce0db269be888432"
    "414c16db464a6600098877d776e8738a8f1bc9264fb",
    16,
)


def atan(q, h):
    """Enclose h atan(1/q) by paired terms and an alternating remainder."""
    x = h // q
    y = 0
    j = 1
    while x:
        y += x // j
        x //= q*q
        j += 2
        y -= x // j
        x //= q*q
        j += 2
    return y-j, y+j


def initial():
    """Return lower approximations to S times z*A0, z*C0, rho."""
    h = S << 48
    xl, xh = atan(5, h)
    yl, yh = atan(239, h)
    pl, ph = 16*xl - 4*yh, 16*xh - 4*yl
    assert pl > 3*h
    rh = 2*h - isqrt(3*h*h)
    rl = rh-1
    assert 0 < rl and 100*rh < 27*h
    ul = isqrt(h*h - rh*rh)
    uh = isqrt(h*h - rl*rl) + 1
    a = Z*ul // h
    b = Z*ul*rl // (2*h*ph)
    rho = rl*rl // (h << 48)
    assert Z*uh <= (a+2)*h
    assert Z*uh*rh <= (b+2)*2*h*pl
    assert rh*rh <= (rho+2)*(h << 48)
    return a, b, rho


def product(v, w):
    """Floor after dropping insignificant bits of w. Error below 2 units."""
    q = min(v.bit_length(), BITS)
    return v * (w >> (BITS-q)) >> q


def decimal(n, places):
    # Keep every conversion below the Python decimal conversion limit.
    chunks = []
    while places > 0:
        width = min(places, 500)
        n, part = divmod(n, 10**width)
        chunks.append(str(part).zfill(width))
        places -= width
    assert n == 0
    return '.' + ''.join(reversed(chunks))


def check_format_limit(cell):
    """Prove the old Gaussian JSON cell has no legal interior endpoint."""
    base = 10**399
    limit = 2*10**199
    # Obtain a pair bracketing the midpoint by continued fractions.
    x, y = 2*cell+1, 2*base
    a, b, c, d = 0, 1, 1, 0
    while y:
        k, r = divmod(x, y)
        if b+k*d > limit:
            break
        a, b, c, d = c, d, a+k*c, b+k*d
        x, y = y, r
    k = (limit-b)//d
    a, b = a+k*c, b+k*d
    if a*d > b*c:
        a, b, c, d = c, d, a, b
    # These checks alone are sufficient, regardless of the search.
    assert b > 0 and d > 0 and b*c-a*d == 1 and b+d > limit
    assert a*base < b*cell and d*(cell+1) < c*base


def gaussian():
    a, b, rho = initial()
    m = (BITS+2)//3
    x, y = 0, S
    for j in range(1, 2*m, 2):
        assert 0 <= a <= 2*S and 0 <= b <= 2*S
        x += product(a, y)
        y -= product(b, x)
        assert 0 <= x <= 2*S and 0 <= y <= S
        a = product(a, rho)*j // (j+1)
        b = product(b, rho)*(j+1) // (j+2)
    # In grid units: numerical residual + rounding allowance + tail.
    radius = 8*(abs(2*y-x) + 512*m + 16)
    assert S < Z-radius < Z+radius < 2*S
    scale = 10**PLACES
    lo = scale*S // (Z+radius)
    assert scale*S < (lo+1)*(Z-radius)
    unit = 10**(PLACES-4096)
    assert 0 < lo % unit < unit-1
    check_format_limit(lo // 10**(PLACES-399))
    return [decimal(v, PLACES) for v in (lo, lo+1)]


def transfer(g, d):
    """Centered uniform kernel. d=1 for rounded search, common multiple for proof."""
    f = [0]*(len(g)+3)
    for j, v in enumerate(g):
        w = v*d
        if j % 2:
            f[0] += w//(2*j+4) - w//(8*j+24)
            f[2] -= w//(8*j+8)
        else:
            f[0] += w//(2*j+2)
            f[1] += w//(2*j+2) - w//(4*j+8)
        f[j+3] = (w if j % 2 else -w)//(4*(j+1)*(j+2)*(j+3))
    return f


def trial(n):
    scale = 10**425
    g = [scale]+[0]*(n-1)
    for _ in range(500):
        f = transfer(g, 1)
        g = [scale]+[v*scale//f[0] for v in f[1:n]]
    return g


def uniform():
    n = 240
    g = trial(n)
    assert g[0] > sum(map(abs, g[1:]))
    d = 8*lcm(*range(1, n+4))**3
    f = transfer(g, d)
    g += [0]*3
    scale = 10**399
    lo = scale*f[0]//(d*g[0])
    for sign, endpoint in [(1, lo), (-1, lo+1)]:
        r = [sign*(scale*u-d*endpoint*v) for u, v in zip(f, g)]
        assert r[0] > sum(map(abs, r[1:]))
    # Additionally evaluate the Rayleigh comparison by exact integration.
    common = lcm(*range(1, 2*len(g)))
    moments = [common//j if j % 2 else 0 for j in range(1, 2*len(g))]
    weights = [sum(v*moments[i+j] for j, v in enumerate(g))
               for i in range(len(g))]
    num = sum(v*w for v, w in zip(f, weights))
    den = d*sum(v*w for v, w in zip(g, weights))
    assert den > 0 and lo*den < scale*num < (lo+1)*den
    old = 5716677529049893535754244637475423549764778280370224944
    assert old*10**344 < lo < lo+1 < (old+1)*10**344
    return [decimal(v, 399) for v in (lo, lo+1)]


if __name__ == '__main__':
    claim = uniform()
    print('Gaussian K=1 full enclosure', *gaussian())
    print(json.dumps({'interval': claim}))
