#!/usr/bin/env python3
"""
Exact pure-integer verifier for a 1,310,719-leaf rooted binary tanglegram on the prime
n = 5 * 2^18 - 1 = 1,310,719 = 1,024 x 1,280 - 1, proving:

    crt(T) = 429,491,352,100   (gamma(1,310,719) >= 429,491,352,100)

First certified prime tanglegram past ONE MILLION leaves (> 1.31M), first past 429 billion
crossings (> 100x M_17, 6.25x M_19), and first to reach FIVE NINES (99.999053%) of the exact
universal ceiling (429,495,418,880; gap < 9.5 ppm)!

Certifies ALL 2^2,302 ~= 9.3551e692 top-sign pairs across ALL 2^2,621,436 ordered layout pairs using:
  - Exact set-theoretic graft-graft zero proof (1,714,965,711,105 zeros) + dual-verified CSR sparse A, B, C
  - Exact 8-Level Bridge Factorizations on BOTH B (L4_cat) and C (L5_semi = ((0,1),(2,(3,4))))
  - Exact 5-Level Constant-Sign Dominance Hadamard-Cauchy Cascades on BOTH B (Paley H_20 x H_{2^k}) and C (Sylvester H_{2^k})
  - Exact 64-Bit Bitmask-Accelerated 32-Group Separable +-Paired Certification (even (10,6) on B, odd (13,7) on C)
  - Exact zero-variance complete hypercubes (K_8/K_4 on B, K_10/K_5 on C) + global L4_cat x L5_semi HiGHS MILP
  - Constructive attainment check, clade contiguity on all 2,621,437 clades, exact Fenwick recount,
    and canonical streaming SHA-256 hashes of (left_newick, right_newick, attaining_pi_L, attaining_pi_R).

Pure Python 3.12 standard library (array, hashlib, json, sys) ONLY; zero floats; zero '/'; rejects -O/-OO.
"""
if not __debug__:
    raise SystemExit(1)

import array
import hashlib
import json
import sys

sys.set_int_max_str_digits(500000)

N_LEAVES = 1310719
R_DIM = 1024
C_DIM = 1280
EXPECTED_CRT = 429491352100
EXPECTED_MAX_G = 8788921

# Compact exact witness specification (18.4 KB packed sign bits + MILP 4-leaf / 5-leaf tree multiplicities)
D5_B_P_HEX = '37e0f24f2a81522765ae776e5ec23269dea606b87e629a1752fe5111740b31daff2cf32c990c3fbea4f186c4d1291dffb3707918eae2fe32dc2bd7f5dcaab9c55c008c60cdf5906ab51f254f5990e9b10a08864f27891c88863840ea30417d435014dc229630c8dcdcaf3040f24716e46a66ae3c9983ac2a8c13f2dd00cd9bee539095c46eac8c23b0a1c790281fb5480d569555e349f9c7e6650da675e2ec04122382ea65bb5f62fb14f01caca94e1669e7c7dbacceb416d3f2d9fbe7f0122fddff29b69c763e4bc45b360fe625ba87b6cae2a1b83bdcbad27eb78c521a6fb8d1856f180f49075e1241dc5a0c49f027cacb6578f4bb7913e41ad6568106e15f2e6e86fb0b4a7a94cdb75270f0b6edbde887b561d3fb023a9342f51fc0e3a33d1180f119583618ec41b85b82b69e41654f50cf62fc1c603d64dfe5f23e1f7f3380f96b0d29caec6470fc8a2e2028243dc9460ebd4773f129734510578f22782b655989eb6e373037b3c866cf9a0def4913c3dcb5899f0f63dd5cf2648ae91ecf5fe80307265c4fb708712e37865f73289527ea106a6eb81bc19cbe3aae7111727edfd5b735ca946664ef9f1affa4f31e970b762ec391b1aa91a7522e6f02dac0275ba42d222d613616e9c2ce09c4debe03faf160a0eff4e61be3df4ba92ccd3db3ecd59caeb30f80a0a024930da2b1ad7dbfb8a31a16638e0cb49b5daf2bfa56a12a1d2b855566e93968df29a739ac0b7b026355c791f3a887c9b19348f62860910bdcdd2ba564ec29ae2d01ea3b92a6871c15f216aa057ae5b43d60ad6647623f284706da9ff11b0e16a2a484e090aa7b66af11689db68e288e89ea50813243ff4f28eb2c313199b8639d7c0e48a872ad406645860d0bda5b7d9fb07fca85d261413ccb9bf15dfc529a90762b9444adfb93a223eb3780cfc1c2c9e821d29a23e4d20dca552c13f544ba2d9f3a8b2050953f48bea6cf76c85b71e1385fd247ce4f41945efbe89cabaf1bbcdc20348b039a94a557a9b2864e672776db6f9ef64ef44c976edd6a2547b422aa43dab4ab0daf3b853d02de3c95ad1fe1076553bb694b5969789dd9c6037341dcb885f4f2aa43ee8deab0eaf531a24931f29f668a70aad689eb26c26c23aa5f3f85c7afcf0cde0ac2f9b54cf94960a8df85675055d0893de1c7440f472bfb9b9ac394db042725c7e1fbfbd6c0ba1de4dba8df4ed3eb721f4750866e6e3db70f3f18b786cdd5410b8edf6f6306e25ec4257c4c0d3438205d57d20b194e0c838c890f8b89a1f5ba529bf5755d973c9fcf38439ad8925a6e7d1617a7da562a4484e70dd946ba4ba7c6ced2f673d09ea783742dd14426751ac563f8651b751fff6b41582c6291565c70a862472930c869211c3064cd73c01d76e753552eb363d250bdad73ca385ab00431a9c27101e9c929ed72da2ecfbe7275a2e0a934e147200b6fd804284b7e11cc0f58a3d2e04fd17a4e08a2c4a4f20988e8787384519afbc0fbba96e17384b705673c50748fd79c9f95e1ab0dad004974fe87335067c64b0d3a5e012205d66901806b93a5f30a55b98c3845b571ae279e157f3e147310fdf35e099d91710bae282ba6b2620c16351e3fc3cfd922956c571eaece587e791c81e04d0c631c6feb6ded6b202814378b37bef785e0facc42f967e91710f1aad2a0f4829be815b3ebbe22323a217c9003529a7c6ecea6eae68cb166cdd8e94fe426fafefe776050ae6deb03af1931fc5a315345e63d8c34a83718b2f1213e28b11c508ac0b1ea29a543d3e7e7dfe02556db9f6c29e319aa1e96d0c51dc42fce0be05109f0e777274f9473587d6dc527045bd80796ba98f39276bb282b7136d6e36463e7d58f5a79d353660ae70c17cc5f1137ffe6435fde68f5c9106a6470838e72a90e1bb5b9f8b5177e75779143c44114f46f0da097815986afb716540258cbb06dcce6ab443746b3156db3fefef48806c1729c5d18cd357722f4327adf61ed9eb3dd6d3e6586821034cdec477dafe5a6169ac2d0b500f016e855f0ed63ef3dc91b5a14eec16ce75592fe546f7ed652d9aff779a7ac2d71915f20f9faefec36f627a326f781eb13d3845c56bd20f7d1b3dfed98ca12e4b1769801dbb48c5d0897f4b7c8965680150e69234c25ce30cbd8afaf9fc811e4888d09e681657e28ccb01073eb6c68d95a2c693c875012bd45d6833f092841f0136cdef51a58cd56543106e841d425e34da5aa020c1a45acad174dd76da3335d46317bb1e494d5996a7fb16842d75f5187649c8115ddfa7fba9e0f886ff1a4db013eb4ca17eb4a54310c891f2d6ab5f67d6b6f11ac04fde89d572bc65340b9e50f4b2a40f2222e4209b30aba0c7e0713bd6397c5beb21325fd93445c17019140d75af64717a8a11a94bd026643136e5f21ad1b4bd578af4976079fa6d36ae588af21f699b0e615eb68912e94d84e8c16ed4f556a3708cfc7c6c538fd86c3ab27f193e6bf534e86d370b4c14c2bb7d19a067b854a039fed4dd3054634a07348b330aeea3a54b20e301102aa060348a75e1f24fe60d988c7042273905cef7d24836fa007f5b47f840a4dec63ddb1aba3a03f65e997a05c98e6f6c97199eb796c702638eb90576c98aca5e941413be3564f2cfc2fec73330c35faf183fdc3a3ccfc469919b2d0eeea250443874f317e437f4b18e4f12cc438d5c5933142d3b679a75c8d1c09d8587c8e00f51568f53108b933c2f344ad79bf125d236267207f07eaf36f3d2905514543cab1ac832a5c3ced9c175dcc6fe76d1659e28e772104d20bb330fa87f7f9be5411cd8539cb5e3977ad18547b2a4e206ef6e7d56935fc1f5ab32e5e226ff4a6f78afef84617787f2ed87dc389ef577e735169c1b535c5b41635b72d650f726b29564755a47bbd1f39e886fa08aa86931fa238bdcd198e2c2caeae6aaf7eb8306f8c2d8f6ce211b15ff584bdfd0d99f5d833bf46805a345a123d984c73d60b6c9d47917ff0216b059b49a04b8ad03fa06da8a3b2993b9e65f7deeac05940ad50f39f2fa18e6feade2b40770609d05c290812da67e60da53e7ac75f977fb5153495e835f9873349c0ca7d58f150a29f9e181de183bb34e3e3354aff2f3718644ec3c1e1078723ec2af3c46757aaba8dd9e7bd1079813d1d5924c9f62fdb1c0b10d0a431cdd20ec9929d4adfcdf07e97caaad794b2d9c62beb204b3189bc08abbc194200b9e716ee298781ab0414ec305c7b98467ad5ae407aac9827da90b27d32601a19e8d9643f25d90f4b2abe469f62154a43a9061cc6f6fc6a3292b28108f201d767cba4f0c81c4afb772eb18b8bbf2711f69ffb8d42212d85ece68081b24acd43e1dc148df98441f921f5ea2eda81316a57eb8c8f13fcad96508304cc3d38bc1b41956d9a41a474421660678803a43d7079ffea9c02c02ed8be1ebb48197ce0ed9624be2e60467d9b9284ad3c770dd012e8d1f4f8cd632f2c7dccb2e0f27f236f54c376deb65048c4b5de3651f268d687513143900533a785760b99cafa09fb7d83d911987b7a11736bada3b63f595288ae25cf2014ac34e9f0a75dff8da9ca436e8be696cc9b8a220bfaf152269bb7f965581a64b608a9'
D5_B_Q_HEX = '6c98d55636f23770979c185df4e25fb2c46d26b326fb0c43ec097f50cc1a4782c0167f7639739a55b1eb7f9b69f671d4eb50f69ab70096985ce26fb154f1500e93d76043608a0a89dbc60cb3b02dff159b6ea10620ed528afcb41ecd6cba163d01660b5fed9ef069223e7e845fabd2a558d294d5437cece330de423bbe5560142bc3c953d772c68bed5b41382e64983783aa2c6c337c4f5ede430bd324f6bea5491ca1570205c932392f710918abf8a36adc8d67fe7c301865a898461ed99e847c0f1728359670d1ffc1d22ebe429ebaaec2e64f315a5bdeed866e6ddb508cd2fa1f48c9ecd073dd1357a25f04886d6e6df715b388411663bd4060b8b6527338425da9da3c53549c04e41b4845c7823dbe2eb477bc42a47363f97d2211df86b24226a3c52242a76c1f6444af843f7324c62ab8c7571ef617b14a97a7b0022e43f43bb6f7f1a3bec45e98ebca622997fe1711462551f36637e3089a4f7d212a80fffe2239c1634e93d6dba860bffda64c57d9c4f12ed0926d8120e8a72e511e4d9322cdda918352a326d4c7b94d6d435e42b0f2e204eb9821e977776dafdfbaf36a618bd2bdc426816e31fb3d0215c0be2e83713331484d23d4125a5b6a97b846689016457d1927c785d4f08a8e2c7880771009d4db5f7e458d0100e702c8b9abd32e63309079b7a65e6db39ad307d1bf8f8085f485a988cabdcb73dc6a550b21ea2140e6baa674b375cc032ac603c7e52a6b35bfb55406827830df209622daca71d333bc3edbf5b7796fd12be8abf42ba31d86e7c799146ac44c506c207f25bdf5969606bac5659e84d8db832a266cb1f8ccab03df426e977bcf50f3819859c277117fcac49c5f78a95328c16b4f0fedcf57778948ded28e68f83dbb56b7c1558b9e8ff4c54f900fbc5c0e1e9f481a9f8a6523db89bc2d28bb33604b5905a3671ebed58ab7ba830700dfc2c6ba2e24978ded6bc7526be54bcd3ddf18ec4927219e92648fe0972b56eddab3ffcc442416399facd4c2a99f9a3c56b14cc1ad0adbb2513b2e5f35f0e1a049af23cfe6de57131c35407ef16d0e641ec29ed276b95db592edf85f6ed1beaeea73a8594d0902536e7dc8c863c8b7a167cf1bdf8ece2e0c5533dc09811f47dc6f50aa761079253443215dcba840037db7fe9973854b37c2ce35341e45ea28f8dd6467ab4a1b4221604d6202d7c7ac6f1ed064669cbec8ea1d1064383233bae94f044e53c5d211a2fcd8815aff5bc75667e1bb10804ae9e21a7105d885f4866d5c087320a62cac30bf41c3a140e2a463a6836529e4b69a7d1ba00719a2a90215340cc7619e859cf096f3662c602ba831d30a121f08cad09371c270dce597f2450780a600f10ed31216aaf2548831544e11f7a0eb6e7b93497570de7c43fdbd26584ca92e8d455b5bab0a16b51e231caf2b2c214bf9bbbeb2e71595d5fb16dff9e779bcf10a726f0a309f22220a134fe8869c7e48b5b0edb7b646e0680abd6baaaecb2863907236f2019d50f5d256ddedd656f3187fcbd94ceea832fe7c68ddefb4f1eb0b3f262b4559e3e7b41e73d3853dea82ff25a422b8e0d21138fbdd37b295d1bb2eafd0ab5d943466ffab29db7c386e782408cc860051386f631dd6a0254bba46f2355175cd63fd91e79ac94bde9a2f38ffdc6890a0c6a21e14748bfab5893d1b314dbfcd864fa310e22e7e65c742af7957996da48af63e076a9cc349dab6e57b31b8f0d08ddf1bfe01a553b1c003c86e2440a2d098a361fba2374aba0cd7b44c3cb9a0d841095c7134621b903a766d9114aba2a1def073c25a541f8cd0fdefdd5d8be793c44eb8901c831b4d8018cc2432fb9533ff47af4f6969dc9fd9170abcca59251dcf6a56fda298d542755d1e196ca3c780bee688ea07882932110fb750f6cd9f1944c58c5eb69f1cbdbf308f157a59d2b6f39b8106b437b9d57baf89fd2583671e721ad3d6cb70986161f782c30dd84812ef6da8cbdde30fda69010426627e320b1639ed1250766421dc4055aa8fdc9e282a6cf9b1c9c59f95f03e82c8fad415bc0701ac51d381123984126691d58cd6aa9b9dbf45d32ec00bc7ce35671e38bb529e452d8d571fe3e19e9d38b12376fe4b70c58eec36ffd95d7936fb3b9371be73f857d269509569d2502e3fd37b5dbd53'
D5_C_P_HEX = '71b9398e93ce4acedcf1ef066cec33d1b636c10064da43afe2515ff831d2c824312e4fa49e7d165a592f4f2e247f5eec53c898092699fc85755ff3699a155f0ad3e733417cc3ad933c7fc2badc12ffb59cd1632a95a91a2527049c28dd92fa6af3dbe7625800669bca02e231e75d7e1d93bbc30543cb7295f80e4626e6b11b327abbf6a5832a6808d16fc5726abfe089c87d8ca5c9ee42d98da86f92d3374f8d948c909c6d50ff293dcd0b3d07bf769e78005ecef3fed3f41ab02585920cadcf45d484fc1cbddd51bee13973f81a158cb68b7208b6a26775b02dc309202f5bc42e035ddb67b0c684aba28db9b111bff1f0d321cc4bfe7115eedb89aff5bfc69ac64ff6e170cd4b04a30bf6954d7a0b712bc8bcde0896ece2191c193cff708bff4665bd16828b094ef2e6871a00ec2c7eefb7d2d22099ea4b509f54dfacafe09d0edb2003e1b4ad16ca61bb3c2e5ab1bdcfec66ee6f3c9b05e2d2432e9d489b95225cabb4f5a1c03431f478c3c40bb4f9cbd6bf99390864d1663801c42de10889726efab4b0813e745bfa5ee81ccf7122efbf889a9593f8a000be9b1f0131e3059cfefce329a3655a13636417ae617a2aab4d33e243a97a001d22124b7fcae17aadb6352541feb798e5b675a344a783a9cf666f2f1319ec6269508e7a50cb448096a0570220caefd19ae11b4dc623080ba9c6618575e39f6ccc71be1805e6bd4f811c34a320a2b30920c3b5c6aded9bc4b6cb21073320bbd7ebe5ecd8f93d38d9cd06251881a778a5c2e0d14d7122fc9bb4d19cbde6f822822344125632a4b8845b17c55e6374a66508f48f3f75ab7bcd1c637ecd41cf9308380fcc387640bca68d76361a3460e75469b3d778113fefeba78f954a340643c8e59093b9837e25859fcfdb740fa1d750effc9644516d9643e6a5a326c53a1ed802aee7c6f54776810e68e27c45e27ef3e0bc686a7631fe1804de6dc2fb5609ca68b71b56a33b027909b94b34624eb7dbc0573dcd0ea6595fd9dff26c128b60e8b38a1b2bab9eb17cab2719dd41a6efbc9951c14b0bb270318311150bbeaaee985bd0e07e823de42aa8a29c5589638e0cdcf1f10ec3a368af562e531baf5f5d71f8ea169adb466cd4079005b8bb0e08f8f8c75f3e038ec170ddbd3d29929b582d39227e913e9bd26f43a87ae40df99d0fe8658772994b3af7fb972e1aaa459fbbab2234a452364ab3f1cb0dea5df0e52101d85d1566ccf51ad2cd9bc16c50a1b10be872ba82207f6b5d879fe3733251aa0eeb85af202b630573e565a2285a7d475af0baf71caaeea02f770917f6748a69b4406bf6d92878d6dc22570ab2ff6728a7f37cd313615e00b790543825c9c68ffa481986740666598d7eeabcb077905a5e53f068b0afbebab776f343fc7b8059ce9888cf3dd1759b632e92dd484504fd8ed936f9dba37cb42db93a4053e82969fce7dbde966df55d9ebff71a21f5ade82fe8f3e8ae6e132c2151c43b1556800889f3f80a8109d8b856cff26b55476abbfef91afdd9cc51d3d0679b9d0bc0b981fdb4fbc6d507473b7280f442cbfaa078d5c6042d44815876860e97e231ec13d11295388c6230265785d2b400a40335abdd73b62645785a9b96d9c273821291987971584a55fb3b26df3494bf318b0bd63758549c630e7cd3198b44d29e1a01f7119a49d6741944ac6dda577d9bca18bab82b9e4311fbb017ae82d0a5a53b612413e611241466c48509036e599c89a31cfe45e4144d76bd146b72014c29ff92be7a503df3c5899cbcd3649db5cbf96fdd8b8f316b8369b3474e5124262fe37e18b6393884b6b8790d90b2b0458210ac37788e915ba172b2fc5149434f344fc1940626e10927a238a786c40636db5b1a7898bc8aafa17dd7332e12f72e2820fefc9b8af46898c8527210defdb931100d867567ca0fb33b960276fa92da9eee16c0ad9c52ff3930f368b86ae316e5df53efe9e6d00db005f4a0a36473cb8b98f1c17c35499fc3edebf509388c6adf52e4505c47a98398b31f70ea59752fd3d6bd6e3881fd5531eaa32a9fb4b4abc5985c13e753293f08b564da8adce0f81faa07663d83d4f63415a29f04beabc1fabfe6cd5f559fc107559e28aa11c8f9f73b0c6c7f70ab8c163c31b94caf8f23ebb6fb9f0142b1240c17f174acad0a4b2399df254af1400355c0ccbb8b3ee688f33a9e24bd94549e54a9bddb3ddfd84fe7283d1fcc75911bb3c8e4df3f6b97acf3b50cee434e0f8bac2109eb0866a7bb809cf4a93bfbe972d06df86980f291b2bdb5fb79a57a0607d588af6c097aa390236cd778a3ee607279c648f1c52e6b0216cbdf1d94f81611a058c0a63dc4ac7fe0923a9aa2cc6b4bddbe1fc3d403b87c2ab39750b4c2ac4c9e066b1980c2375ca24df56c92d5623b0b29ef14297791c6ba2d2641e6b7be3cc2877e10836f1ade1d305b579806d57a549783d1e3b76934f653dca77d6bd932ba74deb2cd96db800575bb0b3e6f78058429a4ea79df09964f44657ad134e3f79a08a4bade09ad4380c72730442dbfd91315abfe2bc050b45f0617c3b9a11d3551200b3b6b438818d7854c6252a13596e34f13c4bafd4b13c772059e5d6111c21a679aa812e289cf485a4598b43e168773d803d2a850e9f9844e131eceeff5314f82cca9db350d862237490debecbaadb08527214b4728c5bca314b5321109e4876963c532e655af71a3a5f100a7a70dbb12bb4038b8f2bf4b8e729eacc68a298ab4a14ad7d0b80e2126f1b9a63f7b222f056b80cff65e2813eaa1c8483578fe678da676f6ec7a040ceb1aef7d7edc7ca2b8b9148595cdd7fab273c02bcb4a62cdf1b0ff8d1bf4cc3d7b4109b883d692f0fd11e225332715f1d7b3ea3d6433e4909a8f0206317c367939491e40dac7e5ffab5d99d5e5c82164fb65df2597c319b99a845a00451ed48ace3dafe4c1d2e98a7be3cb1e0b6f13783658224e0881e7f94119f9c3e4676b782309045fdf94f558a8a95cc62c55e0bfc3842c7d833650e9ced9686a3cad2daf10c0a01e6a6a59577c5fbe61e75c569eab714e9f6506adc25a21824e9a69a55a0539c6ded9d586b19ece0b2e951cd1c509a6dc29772419ed6ee96c216eb9c41b38afe9b8e11412f63c242f56ddfe20ccab042697247db3da6451af5f1e507c6b701cde23e7c35309b1a3c85bb08616ad67c458be93bc65671265c6a3c6a5bbb6c36c59ad336d79e673db8cdecb24c3eb812df9e1aeb8a6cf28ba63ec843b5fc28683a21226be1b7f1c91773ce5472646620aeb2313ba6ed723e49a836fbb64f8474387bc7a83b4e5ec3b3437e9e09566e1b94f3bdf614c2e5c8d25829216075f145515899c38bddd4d07a1553d5ca98d026bc62de55871383fa0ef9f36f890af8cfda7cafd9ddb0d8102ca6281b31048e97aade88a9d20f4b719146f16417a1ef6a8595c69947589e9854e153dd0c8d954a17822c147e36eff1ae36d14e7fb5c85a764d4f74545c6ac51d38faf8d6efbbb6b27d82d52066ef6b973fd480efe7302c2b3e78ba3a8b0e83b71baed32323fbafb9b6f63ffd1e6a5ab9df91a9128a2533a77a6ad172524494125c8d70242770a14fe17f06c85d0c263714cc11b6afea05187c23ca524eb81c0d18a443f554ace1fc9b7ed2f89725fa3fac784ab33ecedd4e49030766b7e8da1eb0499e7e26333452d879e04eb76df4c03ccc0f257d408fa47ed9543d56500dfc6ba066526ad8fbc2a4eedc60e8c492fa1196b89f86d586205984a3aba4464b8a7a5591345cb7ee717b0b71682155494ae26a1340b24098753dea643eb584afb795df2b4a0bdf470e2f1bc391a3bac981075c273e51f0aa09319fccf734524a1ee989af789ea2a250035ed98b3a95c8a6d76c88b62ad75f92ae364c9ca4e9f9099baa73e4fcfa5e48194be5d11d7645173f86ade2202c13ac2b16cdd5760f108834e741e3c4f55083c268019c29ac5fa4337fe01de0d0c3ee8520d003c27636d97de654a85c42f0cd2a0bbb2707a33497e6e494f08fa2000587b79d399c5c19bd565a37da43cd63736fe5a0c66a9b4fedda76ad896a90bb2d6416ed8b9c809b2f418553efa277404840b50e500835102d54c4e298e96154d30578315b2270d8640ba8fe23caf3c3c7d60221c78546913ec4cd33a097f65994ac2602cfaf25612a098c4d2a55b2ba0b9d01f1ed4fe2b3f29cb1b181bc0a843fdcaca40c0fa3e902361f95dde335d7f8938791b6a148503c93819efb1d65e77581d78829e1b027c47bdebde04f00a1f870e156b1f5e620e2a2b5931eca6e374eaa93ce3ba5b28f20674815b3d812d20dc4cac58eed10e667bdf319e2405767f62b0fa14c7ff9ad319b657db7cc1712c871f0a1b24931e9efd8e940419202bc5018f85e659ccdaac74eed3856586d345cb99df6bfeea7ee15473b831cc934c9870872d4fafbf4a1c4bf21b4e5f627e3ed8341884414702f3b940732393363882b798d1894e85b992bcde9a572ec8fa63615f3e1c2db07a09d7e2cf31adee236041376a3f107db201bbb3ca2bda53978afd91fddac7ea711a8c50b83d659b697d63ef23e6dc8e81f425d7552cd4bb1ad0d2ae708ed6ee0869684a55b4bd2f68687153580a63542a06abcb8d49a8d55172a13fd9ebb793a20c067d17a0ef67655574ef7965b865d661348809b27226ef8a4325fea7d604e805ed'
D5_C_Q_HEX = '9bf42a098bf9dd00fd5b0c6a1ca3d475c3897fca0bcc14aa5ae1ba6b262496caa7a8f8ccc12b5ec4de1b6efbef180bef2473c5f16cab538c769269c208eb4e6cd459efa2787b5a6692a5d33a7d6dbbc0c2b203dd76e9c3e42b1e94c2a0be5cfe5aaf3330e80412fd07487e813019d0898587c3c87dc88a70bafb1d49b9d217cdd9da8997209fa9f9691d4499ef603edb8807ab2dbdf2114519c61b672858004ded797b64d5a1326b93f9a48fbb8e4ec14e5979bb4878ed7ee2e38200055cb5ff2086e4469de85ce7398325a8b11e5d0be6e1af03afb5494c83c7507c571774c37442b24744aad88537f2547a210969a5a75c6cd62ba5dc986822ccb6d8a81041b9f83c88198973a862ffd5c130e3e76c109cb3bd0c8843a0659b9eed2f5a12347a453bee44245cc53f81afa66940b92d4383ca09d64fe8c8598d9aafd502a72360204ee88787aac2363b055b563fbe07bf42aefa4f86f2bcd09b01557b946d02e250ce02fc44ca1b1084830bd150381918ea45c0b56e67b65d8830c5d6e2f84566389b0240cb0431768d8a07fac3f793c3102b088e388ca44c3c88820bb1c556f345b41ea51edff9c7ace4a0d3aad23aa16c26f24b618843c5e4bfab301ab77a5e3038e11703768108f3fe74ed1242e6e87536c00ccb865c7cc2d14ef9aeaef9aed7d16f54eda8e04f924951a4cdcd0b923255c600a0db0ac1300876dbbfca286a262cab0673a6603ce0fe9cddccd881b2aa70948e0cd2c648aef569029d0683aa8992368693e12c21f80c03180a6ab91d74babc220c86e4ff973f6b5cc48082b95211419218992c364a13932db985e4261a25ead8e957d50fbcb310baf0bf0cbabc2c931b12c10e8135457851ba7ac3d0ab1644f8ef96cd1af879cf9218f6ca5d7dc59151f8d85aae0f5c205e6a6ec694bd05ca326f6b80786e552cf08b0f746b0fe84d48cae0087f524e8dc6842541f3fc24d8904f5bca4edd2ec0048fbe7a7d1665eb199cd4eca2ee7004caa60d96ea19e2f1e8ea68b0ec3b1addc24db9a6a565f8c99280560d9680b3416ac06ab9238aa3869339da3f93e0589099e420f84e559405a9f93ef608debd70d37d4230d82c873de1e62515ab676731bffc6d02bb58b7afa925597e85d70cb6698fd4fc07031cf48f03212fd238c545d8e5d49075b25427587b4d07b61aad3ff688010c39c972334ff14ef1fc9279e5347112bcda26fb277743c3404af79d844d27334c159ec3267081aa108d0774af65ae9195e109c38d4d718db25b92dbd4484ea02911bbba8728d8fe32a69daadede19a42e6efdfcfddf65011732db35f1936b1f8fa0d26f0858723db96b10956299ae8676d568af4af2d92637f69453d89e03ce598eff83367f28fa379c161e37ea0889f91da6715d1e25af3727580b46fe000aaa17b37cbca9fb79e6aff3f2313d732da3b9c3d9b8c6b72f97c594181a04f111d9f298b810894b4fc111ae9b783aac09b5407f59be5774b6ae6ba5f38a6a0ef5b9b45a27753703fbebf341302ba58d3d32c4fb69aa1268036fa56c8488dc90c02c0f18d770dce087f450c675c49e23d2cec0c1763cb0a7ae83c2fc5d44c64a569097bcaa1f6973cd58985759f8470a7007f92c114824dd8cfdfd151ae6b635cd8a5e040fc36afc3e9215f2d9aaf8cce28b4abc9890ee71b1246104ecb568d7578605b28b47caee710242c9607b381a8b36667e092c6a0ec1d004ee5633d5ff8f2ea22a645b1fe320735d3d06b2ff029a57ee332962080b2c48c5f8c19a5373030d254bdfa64bd8d7d1f8e9a8b9ac37347b9b4c0cff0998336d274dbe9e7b9f5cc31bdd9eed71db7429262a9c0019cb17834f299fcf06aca8007e07ba1371742a5a8b88728538c24698c160d14b224a357f1ad0f9bd2048236f4c6ff825696b14656332147ef06706a770be34f54492639c546f5a9e166982e0e135211fcabc2a2360cf66db3c90548afc9c41b2d38d82a8fe7e770550421d02329584a47e463b95445222f10e80a6de1a84b8829b28c50891ef1216826687b7433a119fac94da925afd68476f52030598d7b3454fb4e5463caef3846ebcd1eaeb89c97a2c3d828b848f8a9867c077dd8a1e6c0aa05a3571938f7e659de7fba116a04b733e76102ae4e549680aef5a9e9d6f9fc6c54ec10f0c6647033ceeaff5c8447d465cb0108c324591ced97341b84284f251a5d3625938e753aa50ab872bdc3c3bb06cd1e345153673c077fdb0ec96c5b7a56b16592e02d4b9b89568447eec133a7bb9f3731860feac0efcae7a0e4282fed73a4c0e594fefad42cd83181696ac3d54fe10f9e384c7df9f60d34a766607ba7b26a0d8091c82aa9c77a4c8e618085c8cc13be5f5af3622f3982036ce380f1b137513d7ffcdd582b64931a86c761aafcd626f40134adede24e1ede19e5fde5607abc76b16e4e1605dbce1b5095bc15c644b1b5c79bb2156337b796c4af1858ebe01c1cd5e2255dcb5f6d783a508400a6985e524f12ef5cfc341b4dedf372a8766ff3c3380'
L8_B_SPEC = [((((0, 3), 1), 2), 327679)]
L8_B_HOLE = ((0, 2), 1)
L8_C_SPEC = [(((0, 4), ((1, 3), 2)), 98303), ((((0, 3), 2), (1, 4)), 65536), ((((0, 2), 4), (1, 3)), 32768), ((((0, 2), 3), (1, 4)), 32768), (((0, 3), ((1, 2), 4)), 32768)]
L8_C_HOLE = ((0, 3), (1, 2))

# Paley Type-I Hadamard matrix H_20 (p = 19 == 3 mod 4; pure integer quadratic residues mod 19)
_QR19 = frozenset(pow(x, 2, 19) for x in range(1, 19))
_H20 = [[1] * 20 for _ in range(20)]
for _i in range(1, 20):
    for _j in range(1, 20):
        _d = (_i - _j) % 19
        _H20[_i][_j] = 1 if (_d != 0 and _d in _QR19) else -1


def _isqrt(n):
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def _comb(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - i + 1)) // i
    return r


def _unpack_kgroup(ng, np_rows, mz, ma, p_hex, q_hex):
    pb = int(p_hex, 16)
    qb = int(q_hex, 16)
    P = []; Q = []
    pi = 0; qi = 0
    for _ in range(ng):
        Pg = []
        for _ in range(np_rows):
            row = [(-1 if ((pb >> (pi + c)) & 1) else 1) for c in range(mz)]
            pi += mz
            Pg.append(row)
        Qg = []
        for _ in range(np_rows):
            row = [(-1 if ((qb >> (qi + c)) & 1) else 1) for c in range(ma)]
            qi += ma
            Qg.append(row)
        P.append(Pg); Q.append(Qg)
    assert P[ng - 1][np_rows - 1][mz - 1] == 1
    return P, Q


def _paley20_sylvester_entry(row, col_idx, nr, n_cols):
    """Entry of zero-sum orthogonal Paley-Sylvester Hadamard submatrix H_20 x H_{nr//20} (last col flipped so M[nr-1][n_cols-1]==+1)."""
    c = col_idx + 1
    r20 = row % 20; rp = row // 20
    c20 = c % 20; cp = c // 20
    s = _H20[r20][c20]
    if (rp & cp).bit_count() & 1:
        s = -s
    if col_idx == n_cols - 1:
        lr20 = (nr - 1) % 20; lrp = (nr - 1) // 20
        ls = _H20[lr20][c20]
        if (lrp & cp).bit_count() & 1:
            ls = -ls
        if ls == -1:
            s = -s
    return s


def _sylvester_entry(row, col_idx, nr, n_cols):
    """Entry of zero-sum orthogonal Sylvester Hadamard submatrix (cols 1..n_cols, last col flipped so M[nr-1][n_cols-1]==+1)."""
    c = col_idx + 1
    s = -1 if ((row & c).bit_count() & 1) else 1
    if col_idx == n_cols - 1:
        if (((nr - 1) & c).bit_count() & 1):
            s = -s
    return s


def _hypercube_entry(row, col, k):
    """Complete canonical hypercube row (2^(k-1) canonical rows repeated, last row all +1)."""
    if col == k - 1:
        return 1
    nc = 1 << (k - 1)
    mm = (nc - 1) - (row & (nc - 1))
    return -1 if ((mm >> col) & 1) else 1


def build_witness_trees():
    """Deterministically materialize full 1,310,719-leaf rooted binary trees L and R into array('i')."""
    PB, QB = _unpack_kgroup(32, 64, 10, 6, D5_B_P_HEX, D5_B_Q_HEX)
    PC, QC = _unpack_kgroup(32, 64, 13, 7, D5_C_P_HEX, D5_C_Q_HEX)

    def build_L():
        left = array.array("i"); right = array.array("i"); leaf = array.array("i")
        top_list = []
        for t_tup, cnt in L8_C_SPEC: top_list.extend([t_tup] * cnt)
        t_pos = [0]
        def add_small(t_tup, lmap):
            if isinstance(t_tup, int):
                nid = len(left); left.append(-1); right.append(-1); leaf.append(lmap[t_tup]); return nid
            lc = add_small(t_tup[0], lmap); rc = add_small(t_tup[1], lmap)
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        def build_row_graft(r):
            is_hole = (r == 1023)
            items = list(range(1280 - (1 if is_hole else 0)))
            def rec(sub, depth, path):
                if depth < 5:
                    row_d = (path << 10) + r; nr_d = 1024 << depth; m_d = 13 << (5 - depth)
                    sh = depth + 1; off = 448 >> sh
                    A, B = [], []
                    for i in sub:
                        if i < 448:
                            if ((i >> sh) & 1) == 0: A.append(i)
                            else: B.append(i)
                        else:
                            s = _sylvester_entry(row_d, (i >> sh) - off, nr_d, m_d)
                            bit = (i >> depth) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                elif depth == 5:
                    rp = (r >> 1) & 63; qs = 1 if (r & 1) == 0 else -1
                    Pg = PC[path][rp]; Qg = QC[path][rp]
                    A, B = [], []
                    for i in sub:
                        blk = i >> 6
                        if blk < 7:
                            s = qs * Qg[blk]; bit = i & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                        else:
                            s = Pg[blk - 7]; bit = (i >> 5) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                elif depth == 6:
                    row_d = (path << 10) + r; A, B = [], []
                    for i in sub:
                        s = _hypercube_entry(row_d, i >> 7, 10); bit = (i >> 6) & 1
                        if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                        else: A.append(i)
                elif depth == 7:
                    row_d = (path << 10) + r; A, B = [], []
                    for i in sub:
                        s = _hypercube_entry(row_d, i >> 8, 5); bit = (i >> 7) & 1
                        if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                        else: A.append(i)
                else:
                    lmap = {(i >> 8): r * 1280 + i for i in sub}
                    if is_hole and path == 255:
                        assert len(lmap) == 4 and 4 not in lmap
                        return add_small(L8_C_HOLE, lmap)
                    assert len(lmap) == 5
                    tt = top_list[t_pos[0]]; t_pos[0] += 1
                    return add_small(tt, lmap)
                lc = rec(A, depth + 1, path << 1); rc = rec(B, depth + 1, (path << 1) | 1)
                nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
            return rec(items, 0, 0)
        grs = [build_row_graft(r) for r in range(1024)]
        assert t_pos[0] == 262143
        def jbal(arr):
            if len(arr) == 1: return arr[0]
            m = len(arr) >> 1; lc = jbal(arr[:m]); rc = jbal(arr[m:])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        blks = [jbal(grs[256 * b : 256 * (b + 1)]) for b in range(4)]
        n23 = len(left); left.append(blks[2]); right.append(blks[3]); leaf.append(-1)
        n123 = len(left); left.append(blks[1]); right.append(n23); leaf.append(-1)
        root = len(left); left.append(blks[0]); right.append(n123); leaf.append(-1)
        return root, left, right, leaf

    def build_R():
        left = array.array("i"); right = array.array("i"); leaf = array.array("i")
        top_list = []
        for t_tup, cnt in L8_B_SPEC: top_list.extend([t_tup] * cnt)
        t_pos = [0]
        def add_small(t_tup, lmap):
            if isinstance(t_tup, int):
                nid = len(left); left.append(-1); right.append(-1); leaf.append(lmap[t_tup]); return nid
            lc = add_small(t_tup[0], lmap); rc = add_small(t_tup[1], lmap)
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        def build_col_graft(c):
            is_hole = (c == 1279)
            items = list(range(1024 - (1 if is_hole else 0)))
            def rec(sub, depth, path):
                if depth < 5:
                    row_d = path * 1280 + c; nr_d = 1280 << depth; m_d = 10 << (5 - depth)
                    sh = depth + 1; off = 384 >> sh
                    A, B = [], []
                    for i in sub:
                        if i < 384:
                            if ((i >> sh) & 1) == 0: A.append(i)
                            else: B.append(i)
                        else:
                            s = _paley20_sylvester_entry(row_d, (i >> sh) - off, nr_d, m_d)
                            bit = (i >> depth) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                elif depth == 5:
                    rp = (c >> 1) & 63; qs = 1 if (c & 1) == 0 else -1
                    Pg = PB[path][rp]; Qg = QB[path][rp]
                    A, B = [], []
                    for i in sub:
                        blk = i >> 6
                        if blk < 6:
                            s = qs * Qg[blk]; bit = i & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                        else:
                            s = Pg[blk - 6]; bit = (i >> 5) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                elif depth == 6:
                    row_d = path * 1280 + c; A, B = [], []
                    for i in sub:
                        s = _hypercube_entry(row_d, i >> 7, 8); bit = (i >> 6) & 1
                        if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                        else: A.append(i)
                elif depth == 7:
                    row_d = path * 1280 + c; A, B = [], []
                    for i in sub:
                        s = _hypercube_entry(row_d, i >> 8, 4); bit = (i >> 7) & 1
                        if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                        else: A.append(i)
                else:
                    lmap = {(i >> 8): i * 1280 + c for i in sub}
                    if is_hole and path == 255:
                        assert len(lmap) == 3 and 3 not in lmap
                        return add_small(L8_B_HOLE, lmap)
                    assert len(lmap) == 4
                    tt = top_list[t_pos[0]]; t_pos[0] += 1
                    return add_small(tt, lmap)
                lc = rec(A, depth + 1, path << 1); rc = rec(B, depth + 1, (path << 1) | 1)
                nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
            return rec(items, 0, 0)
        grs = [build_col_graft(c) for c in range(1280)]
        assert t_pos[0] == 327679
        def jbal(arr):
            if len(arr) == 1: return arr[0]
            m = len(arr) >> 1; lc = jbal(arr[:m]); rc = jbal(arr[m:])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        blks = [jbal(grs[256 * b : 256 * (b + 1)]) for b in range(5)]
        n01 = len(left); left.append(blks[0]); right.append(blks[1]); leaf.append(-1)
        n34 = len(left); left.append(blks[3]); right.append(blks[4]); leaf.append(-1)
        n234 = len(left); left.append(blks[2]); right.append(n34); leaf.append(-1)
        root = len(left); left.append(n01); right.append(n234); leaf.append(-1)
        return root, left, right, leaf

    return build_L(), build_R()


def verify_tree_axioms(root, left, right, leaf, expected_n):
    order = array.array("i"); st = [root]
    while st:
        u = st.pop(); order.append(u)
        lc = left[u]
        if lc != -1: st.append(lc); st.append(right[u])
    order.reverse()
    size = array.array("i", [0]) * len(left)
    seen = bytearray(expected_n)
    n_lf = 0; n_int = 0
    for u in order:
        lf = leaf[u]
        if lf != -1:
            assert 0 <= lf < expected_n and seen[lf] == 0
            seen[lf] = 1; size[u] = 1; n_lf += 1
        else:
            size[u] = size[left[u]] + size[right[u]]; n_int += 1
    assert n_lf == expected_n and n_int == expected_n - 1 and size[root] == expected_n
    return order, size


def hash_canonical_newick(root, left, right, leaf):
    h = hashlib.sha256(); nbytes = 0
    buf = []; st = [(root, 0)]
    while st:
        u, state = st.pop()
        lf = leaf[u]
        if lf != -1: buf.append(str(lf))
        elif state == 0:
            buf.append("("); st.append((u, 2)); st.append((right[u], 0)); st.append((u, 1)); st.append((left[u], 0))
        elif state == 1: buf.append(",")
        else: buf.append(")")
        if len(buf) >= 4096:
            chunk = "".join(buf).encode(); h.update(chunk); nbytes += len(chunk); buf.clear()
    buf.append(";"); chunk = "".join(buf).encode(); h.update(chunk); nbytes += len(chunk)
    return h.hexdigest(), nbytes


def hash_perm(pi):
    h = hashlib.sha256()
    buf = []
    for i, x in enumerate(pi):
        buf.append(str(x) if i == 0 else "," + str(x))
        if len(buf) >= 4096:
            h.update("".join(buf).encode()); buf.clear()
    if buf: h.update("".join(buf).encode())
    return h.hexdigest()


def check_clades(pi, order, left, right, leaf, size, n):
    pos = array.array("i", [-1]) * n
    for i, x in enumerate(pi):
        assert 0 <= x < n and pos[x] == -1
        pos[x] = i
    mn = array.array("i", [0]) * len(left)
    mx = array.array("i", [0]) * len(left)
    for u in order:
        lf = leaf[u]
        if lf != -1: p = pos[lf]; mn[u] = p; mx[u] = p
        else:
            lc = left[u]; rc = right[u]
            a = mn[lc] if mn[lc] < mn[rc] else mn[rc]
            b = mx[lc] if mx[lc] > mx[rc] else mx[rc]
            assert b - a + 1 == size[u]
            mn[u] = a; mx[u] = b


def inversions_fenwick(piL, piR):
    n = len(piL)
    posR = array.array("i", [0]) * n
    for i, x in enumerate(piR): posR[x] = i
    bit = array.array("i", [0]) * (n + 1)
    inv = 0
    for i, x in enumerate(piL):
        p = posR[x] + 1; s = 0; k = p
        while k: s += bit[k]; k &= k - 1
        inv += i - s
        k = p
        while k <= n: bit[k] += 1; k += k & -k
    return inv


def inversions_direct(piL, piR):
    n = len(piL); posR = [0] * n
    for i, x in enumerate(piR): posR[x] = i
    mp = [posR[x] for x in piL]; inv = 0
    for i in range(n):
        mi = mp[i]
        for j in range(i + 1, n):
            if mp[j] < mi: inv += 1
    return inv


def split_top_graft(root, left, right, leaf, size, max_clade, n):
    top = []; fr = []; gr = []
    st = [root]
    while st:
        u = st.pop()
        if size[u] <= max_clade: fr.append(u)
        else: top.append(u); st.append(right[u]); st.append(left[u])
    clade_of = array.array("h", [-1]) * n
    for cid, f in enumerate(fr):
        s2 = [f]
        while s2:
            u = s2.pop()
            if leaf[u] != -1: clade_of[leaf[u]] = cid
            else: gr.append(u); s2.append(right[u]); s2.append(left[u])
    return top, fr, gr, clade_of


def _to_csr(rows):
    offs = array.array("i", [0]); cols = array.array("i"); vals = array.array("i")
    for ks, vs in rows:
        cols.extend(ks); vals.extend(vs); offs.append(len(cols))
    return offs, cols, vals


def _row_dict(sp, q):
    offs, cols, vals = sp
    return {cols[i]: vals[i] for i in range(offs[q], offs[q + 1])}


def build_sparse_dual_csr(top, fr_top, lT, rT, top_dim, frG, gr, lG, rG, lfG, map_G):
    """Build CSR sparse graft-row matrix (offs, cols, vals) verified by TWO independent methods:
    (1) child-partitioned top-down bitmask determinant (proving every skipped subtree == 0 via disjointness),
    (2) independent zero-bitmask method: direct pairwise top-LCA tallying for |cq|+|dq| <= 16,
        precomputed ancestor-chain integer count-DP for 16 < |cq|+|dq| <= 64, and branchless
        kT-node bottom-up postorder integer count-DP for |cq|+|dq| > 64.
    Per-frontier bitmasks keep transient mask RAM under 0.4 MiB even at n = 1,310,719!
    """
    kT = len(top)
    node_to_ti = {u: i for i, u in enumerate(top)}
    fr_to_cid = {f: cid for cid, f in enumerate(fr_top)}
    t_lc = [-1] * kT; t_rc = [-1] * kT
    t_lmask = [0] * kT; t_rmask = [0] * kT; t_umask = [0] * kT
    t_l_lvs = [None] * kT; t_r_lvs = [None] * kT
    for i in range(kT - 1, -1, -1):
        u = top[i]; lc = lT[u]; rc = rT[u]
        if lc in node_to_ti: li = node_to_ti[lc]; t_lc[i] = li; lm = t_umask[li]; llv = t_l_lvs[li] + t_r_lvs[li]
        else: cid = fr_to_cid[lc]; t_lc[i] = -(cid + 1); lm = 1 << cid; llv = [cid]
        if rc in node_to_ti: ri = node_to_ti[rc]; t_rc[i] = ri; rm = t_umask[ri]; rlv = t_l_lvs[ri] + t_r_lvs[ri]
        else: cid = fr_to_cid[rc]; t_rc[i] = -(cid + 1); rm = 1 << cid; rlv = [cid]
        t_lmask[i] = lm; t_rmask[i] = rm; t_umask[i] = lm | rm
        t_l_lvs[i] = llv; t_r_lvs[i] = rlv

    lca = [array.array("h", [0]) * top_dim for _ in range(top_dim)]
    anc0_l = [[] for _ in range(top_dim)]; anc1_l = [[] for _ in range(top_dim)]
    for i in range(kT):
        ip = i + 1; im = -ip; llv = t_l_lvs[i]; rlv = t_r_lvs[i]
        for a in llv:
            anc0_l[a].append(i)
            la = lca[a]
            for b in rlv:
                la[b] = ip; lca[b][a] = im
        for b in rlv:
            anc1_l[b].append(i)
    del t_l_lvs, t_r_lvs
    anc0 = tuple(tuple(x) for x in anc0_l)
    anc1 = tuple(tuple(x) for x in anc1_l)
    post_triples = tuple((i, t_lc[i] if t_lc[i] >= 0 else (kT - t_lc[i] - 1),
                             t_rc[i] if t_rc[i] >= 0 else (kT - t_rc[i] - 1)) for i in range(kT - 1, -1, -1))

    bc = int.bit_count
    offs = array.array("i", [0])
    cols = array.array("i")
    vals = array.array("i")
    cLL = [0] * kT; cLR = [0] * kT; cRL = [0] * kT; cRR = [0] * kT
    cntL_n = [0] * (kT + top_dim); cntR_n = [0] * (kT + top_dim); z_top = [0] * top_dim
    acc = [0] * kT; stamp = [0] * kT; cur_stamp = 0; touched = []
    nz_total = 0; pair_total = 0; qi = 0

    t_lm = t_lmask; tlc = t_lc; trc = t_rc

    for f in frG:
        sub_gr = []; sub_ord = []; st_f = [f]
        while st_f:
            u = st_f.pop(); sub_ord.append(u)
            if lfG[u] == -1:
                sub_gr.append(u); st_f.append(rG[u]); st_f.append(lG[u])
        sub_ord.reverse()
        gm = {}; lvs = {}
        for u in sub_ord:
            lf = lfG[u]
            if lf != -1:
                c = map_G[lf]; gm[u] = 1 << c; lvs[u] = (c,)
            else:
                lu = lG[u]; ru = rG[u]; gm[u] = gm[lu] | gm[ru]
                ll = lvs.get(lu); rl = lvs.get(ru)
                if ll is not None and rl is not None and len(ll) + len(rl) <= 8:
                    lvs[u] = ll + rl

        for q in sub_gr:
            assert gr[qi] == q; qi += 1
            lu = lG[q]; ru = rG[q]
            cq = gm[lu]; dq = gm[ru]
            ncq = bc(cq); ndq = bc(dq)
            pair_total += ncq * ndq

            # Method 1: Child-partitioned top-down bitmask determinant
            d1 = {}
            st = [(0, cq, dq)]
            while st:
                ti, uc, ud = st.pop()
                lm = t_lm[ti]
                lc_m = lm & uc; rc_m = uc ^ lc_m
                ld_m = lm & ud; rd_m = ud ^ ld_m
                if (lc_m or ld_m) and (rc_m or rd_m):
                    det = bc(lc_m) * bc(rd_m) - bc(ld_m) * bc(rc_m)
                    if det: d1[ti] = det
                if lc_m and ld_m:
                    li = tlc[ti]
                    if li >= 0: st.append((li, lc_m, ld_m))
                if rc_m and rd_m:
                    ri = trc[ti]
                    if ri >= 0: st.append((ri, rc_m, rd_m))

            # Method 2: Independent zero-bitmask method (pairwise LCA / ancestor chains / branchless postorder DP)
            d2 = {}
            la = lvs.get(lu); lb = lvs.get(ru)
            if la is not None and lb is not None:
                if len(la) == 1 and len(lb) == 1:
                    v = lca[la[0]][lb[0]]
                    if v > 0: d2[v - 1] = 1
                    elif v < 0: d2[-v - 1] = -1
                else:
                    touched.clear()
                    for a in la:
                        row = lca[a]
                        for b in lb:
                            v = row[b]
                            if v > 0:
                                idx = v - 1
                                if acc[idx] == 0: touched.append(idx)
                                acc[idx] += 1
                            elif v < 0:
                                idx = -v - 1
                                if acc[idx] == 0: touched.append(idx)
                                acc[idx] -= 1
                    for idx in touched:
                        av = acc[idx]
                        if av: d2[idx] = av
                        acc[idx] = 0
            elif ncq + ndq <= 64:
                cur_stamp += 1; touched.clear(); cs = cur_stamp
                m = cq
                while m:
                    lsb = m & -m; cid = lsb.bit_length() - 1; m ^= lsb
                    for p in anc0[cid]:
                        if stamp[p] != cs: stamp[p] = cs; cLL[p] = 1; cLR[p] = 0; cRL[p] = 0; cRR[p] = 0; touched.append(p)
                        else: cLL[p] += 1
                    for p in anc1[cid]:
                        if stamp[p] != cs: stamp[p] = cs; cLL[p] = 0; cLR[p] = 0; cRL[p] = 1; cRR[p] = 0; touched.append(p)
                        else: cRL[p] += 1
                m = dq
                while m:
                    lsb = m & -m; cid = lsb.bit_length() - 1; m ^= lsb
                    for p in anc0[cid]:
                        if stamp[p] != cs: stamp[p] = cs; cLL[p] = 0; cLR[p] = 1; cRL[p] = 0; cRR[p] = 0; touched.append(p)
                        else: cLR[p] += 1
                    for p in anc1[cid]:
                        if stamp[p] != cs: stamp[p] = cs; cLL[p] = 0; cLR[p] = 0; cRL[p] = 0; cRR[p] = 1; touched.append(p)
                        else: cRR[p] += 1
                for p in touched:
                    det = cLL[p] * cRR[p] - cLR[p] * cRL[p]
                    if det: d2[p] = det
            else:
                cntL_n[kT:] = z_top; cntR_n[kT:] = z_top
                m = cq
                while m: lsb = m & -m; cntL_n[kT + lsb.bit_length() - 1] = 1; m ^= lsb
                m = dq
                while m: lsb = m & -m; cntR_n[kT + lsb.bit_length() - 1] = 1; m ^= lsb
                for i, li, ri in post_triples:
                    ll = cntL_n[li]; rl = cntL_n[ri]; lr = cntR_n[li]; rr = cntR_n[ri]
                    cntL_n[i] = ll + rl; cntR_n[i] = lr + rr
                    det = ll * rr - lr * rl
                    if det: d2[i] = det

            assert d1 == d2
            cols.extend(d1.keys()); vals.extend(d1.values())
            nz_total += len(d1)
            offs.append(nz_total)

    assert qi == len(gr)
    csize = [bc(t_umask[i]) for i in range(kT)]
    return (offs, cols, vals), t_lmask, t_rmask, t_umask, csize, nz_total, pair_total


def _gray_enum_bucket_weighted(sp, k_indices, q_full, q_bridges, act_pos):
    """Exact reflected Gray code with exact identical/negated row weight collapsing!"""
    offs, cols, vals = sp
    m = len(k_indices); nb = len(q_bridges); n_states = 1 << m
    u_pos = {u: i for i, u in enumerate(k_indices)}
    pat_w = {}
    for q in q_full:
        vec = [0] * m
        for i in range(offs[q], offs[q + 1]):
            pos = u_pos.get(cols[i])
            if pos is not None: vec[pos] = vals[i]
        fnz = 0
        for v in vec:
            if v != 0: fnz = v; break
        if fnz < 0: vec = [-v for v in vec]
        tvec = tuple(vec)
        pat_w[tvec] = pat_w.get(tvec, 0) + 1
    pats = list(pat_w.keys()); ws = [pat_w[p] for p in pats]; npat = len(pats)

    br_vecs = []
    for qb in q_bridges:
        rd = _row_dict(sp, qb)
        br_vecs.append([rd.get(u, 0) for u in k_indices])

    full_cols = [[pats[r][bi] for r in range(npat)] for bi in range(m)]
    br_cols = [[br_vecs[j][bi] for j in range(nb)] for bi in range(m)]
    cur_f = [sum(pats[r]) for r in range(npat)]
    cur_b = [sum(br_vecs[j]) for j in range(nb)]
    bit_to_act = [1 << act_pos[u] if u in act_pos else 0 for u in k_indices]
    bit_to_orig = [1 << u for u in k_indices]

    buckets = {}; prev_g = 0; visited = 0; p_act = 0; orig_m = 0
    for step in range(n_states):
        g = step ^ (step >> 1)
        if step:
            bit = (g ^ prev_g).bit_length() - 1
            if (g >> bit) & 1:
                sgn = -2; p_act |= bit_to_act[bit]; orig_m |= bit_to_orig[bit]
            else:
                sgn = 2; p_act &= ~bit_to_act[bit]; orig_m &= ~bit_to_orig[bit]
            fc = full_cols[bit]
            for r in range(npat): cur_f[r] += sgn * fc[r]
            bc = br_cols[bit]
            for j in range(nb): cur_b[j] += sgn * bc[j]
        prev_g = g; visited += 1
        s_abs = 0; z_cnt = 0
        for r in range(npat):
            v = cur_f[r]; w = ws[r]
            if v == 0: z_cnt += w
            elif v < 0: s_abs -= w * v
            else: s_abs += w * v
        key = (p_act, tuple(cur_b))
        ent = buckets.get(key)
        if ent is None or s_abs > ent[0]:
            buckets[key] = [s_abs, 1, 1 << z_cnt, orig_m]
        elif s_abs == ent[0]:
            ent[1] += 1; ent[2] += 1 << z_cnt
    assert visited == n_states
    for r in range(npat):
        chk = sum((-pats[r][bi] if ((prev_g >> bi) & 1) else pats[r][bi]) for bi in range(m))
        assert chk == cur_f[r]
    for j in range(nb):
        chk = sum((-br_vecs[j][bi] if ((prev_g >> bi) & 1) else br_vecs[j][bi]) for bi in range(m))
        assert chk == cur_b[j]
    return buckets


def _merge_buckets(bkA, bkB, idx_resA, idx_resB, keepA, keepB):
    out = {}
    for (pA, bA), (mA, cA, muA, rA) in bkA.items():
        for (pB, bB), (mB, cB, muB, rB) in bkB.items():
            sv = bA[idx_resA] + bB[idx_resB]
            tot = mA + mB + (sv if sv >= 0 else -sv)
            zv = 1 if sv == 0 else 0
            nb = tuple(bA[i] + bB[j] for i, j in zip(keepA, keepB))
            key = (pA | pB, nb)
            ent = out.get(key)
            if ent is None or tot > ent[0]:
                out[key] = [tot, cA * cB, (muA * muB) << zv, rA | rB]
            elif tot == ent[0]:
                ent[1] += cA * cB; ent[2] += (muA * muB) << zv
    return out


def _exact_hadamard_cauchy_layer(sp, K_norm, Q_sw, Q_full, q_br, act_set, unique_bs):
    """Exact Constant-Sign Dominance + Pure-Integer Cauchy-Schwarz Closed-Form Certification (strict 4*Q_sw > m)."""
    m = len(K_norm); qsw = len(Q_sw)
    rows = list(Q_full) + [q_br]; nr = len(rows)
    holes = [u for u in K_norm if u in act_set]
    assert len(holes) == 1
    u_hole = holes[0]
    rd_br = _row_dict(sp, q_br)
    assert rd_br.get(u_hole, 0) == 0
    K_ord = [u for u in K_norm if u != u_hole] + [u_hole]

    qsw_sgn = {}
    col_bits = [0] * m
    last_row = [0] * m
    for r, q in enumerate(rows):
        rd = _row_dict(sp, q)
        for u in Q_sw:
            v = rd.get(u, 0)
            assert v == 4 or v == -4
            if r == 0: qsw_sgn[u] = 1 if v == 4 else -1
            else: assert (1 if v == 4 else -1) == qsw_sgn[u]
        bit_r = 1 << r
        for c, u in enumerate(K_ord):
            v = rd.get(u, 0)
            if r == nr - 1 and c == m - 1:
                assert v == 0
            else:
                assert v == 1 or v == -1
                if v == -1: col_bits[c] |= bit_r
                if r == nr - 1: last_row[c] = v

    neg_last = col_bits[m - 1].bit_count()
    pos_last = (nr - 1) - neg_last
    csum_last = pos_last - neg_last
    assert csum_last == 1 or csum_last == -1
    h_coef = -csum_last
    if h_coef == -1: col_bits[m - 1] |= (1 << (nr - 1))
    last_row[m - 1] = h_coef

    assert (nr & 1) == 0
    half_nr = nr >> 1
    bc = int.bit_count
    for c1 in range(m):
        assert bc(col_bits[c1]) == half_nr
        cb1 = col_bits[c1]
        for c2 in range(c1 + 1, m):
            assert bc(cb1 ^ col_bits[c2]) == half_nr

    assert 4 * qsw > m
    assert 8 * nr > 2
    z_max = qsw - 2
    while z_max >= 0 and 4 * z_max >= m:
        z_max -= 2
    cs_ub = _isqrt(nr * nr * m)
    assert cs_ub * cs_ub <= nr * nr * m < (cs_ub + 1) * (cs_ub + 1)
    if z_max >= 0:
        margin = (nr * 4 * qsw - 1) - (nr * 4 * z_max + cs_ub + 1)
        assert margin > 0
    else:
        margin = (nr * 4 * qsw - 1) - (nr * (4 * qsw - 8) + 1)
        assert margin > 0

    z_plus_mask = 0; z_minus_mask = 0
    for u in Q_sw:
        if qsw_sgn[u] == -1: z_plus_mask |= (1 << u)
        else: z_minus_mask |= (1 << u)

    def rep_x(k_neg, sh):
        mk = (1 << u_hole) if sh else 0
        for c in range(m - 1):
            xc = -last_row[c] if c < k_neg else last_row[c]
            if xc == -1: mk |= (1 << K_ord[c])
        return mk

    combs = [_comb(m - 1, k) for k in range(m)]
    res = {}
    for b in unique_bs:
        for sh in (0, 1):
            h = h_coef if sh == 0 else -h_coef
            best = -1; tcnt = 0; tmult = 0; brep = 0
            for sZ, zm in ((1, z_plus_mask), (-1, z_minus_mask)):
                for k in range(m):
                    sL = (m - 1) - 2 * k
                    br = b + 4 * qsw * sZ + sL
                    val = (nr - 1) * 4 * qsw - sZ * (sL + h) + (br if br >= 0 else -br)
                    ck = combs[k]
                    mk = ck << (1 if br == 0 else 0)
                    if val > best:
                        best = val; tcnt = ck; tmult = mk; brep = rep_x(k, sh) | zm
                    elif val == best:
                        tcnt += ck; tmult += mk
            res[(b, sh)] = (best, tcnt, tmult, brep)
    return res, u_hole, {
        "rows": nr, "m_norm": m, "q_sw": qsw, "z_max_case2": z_max,
        "cs_l1_ub": cs_ub, "strict_margin": margin, "branch_steps": len(unique_bs) * 2 * 2 * m,
    }


def _exact_kgroup_paired(sp, Z_norm, C_groups, Q_groups, q_br, act_set, unique_bs, t_thresh):
    """Exact k-group separable +-paired certification using exact same-parity bitmask max(p, q) identity!
    Works identically for BOTH even parity (m_z=10, m_a=6: thresholds 2,4,6, base 0) AND odd parity
    (m_z=13, m_a=7: thresholds 3,5,7, base 1):
        sum_r max(|p_r|, |q_r|) = sum_r (parity + max(0, |p_r| - m_a))
                                  + 2 * sum_{k=1..n_lev} bit_count(mask_p(parity + 2k) | mask_q(parity + 2k)).
    """
    ng = len(C_groups); m_z = len(Z_norm); m_a = len(C_groups[0])
    parity = m_z & 1
    assert (m_a & 1) == parity
    n_lev = (m_a - parity) >> 1
    holes = [u for u in Z_norm if u in act_set]
    assert len(holes) == 1
    u_hole = holes[0]
    assert _row_dict(sp, q_br).get(u_hole, 0) == 0
    Z_ord = [u for u in Z_norm if u != u_hole] + [u_hole]
    br_grp = [gi for gi in range(ng) if q_br in Q_groups[gi]]
    assert len(br_grp) == 1
    gord = [gi for gi in range(ng) if gi != br_grp[0]] + [br_grp[0]]
    Cg = [C_groups[gi] for gi in gord]
    Qg = [Q_groups[gi] for gi in gord]

    Ps_w = []; Qs_w = []; Ws = []
    br_p_vec = None; br_q_vec = None
    for gi in range(ng):
        rows = Qg[gi]; Cu = Cg[gi]
        assert len(Cu) == m_a
        buckets = {}
        partner = -1
        for r in rows:
            if r == q_br: continue
            rd = _row_dict(sp, r)
            pv = tuple(rd.get(u, 0) for u in Z_ord)
            qv = tuple(rd.get(u, 0) for u in Cu)
            for v in pv: assert v == 1 or v == -1
            for v in qv: assert v == 1 or v == -1
            if qv[0] > 0: key = (pv, qv); side = 0
            else: key = (pv, tuple(-x for x in qv)); side = 1
            ent = buckets.get(key)
            if ent is None: buckets[key] = [[], []]; ent = buckets[key]
            ent[side].append((r, pv, qv))
        pair_w = {}
        for key, (pos_l, neg_l) in buckets.items():
            np_m = min(len(pos_l), len(neg_l))
            if np_m > 0:
                pair_w[key] = pair_w.get(key, 0) + np_m
            rem = pos_l[np_m:] + neg_l[np_m:]
            if rem:
                assert gi == ng - 1 and len(rem) == 1 and partner == -1
                partner, br_p_vec, br_q_vec = rem[0]
        if gi == ng - 1:
            assert partner >= 0
            rd_br = _row_dict(sp, q_br)
            for c, u in enumerate(Z_ord):
                if c < m_z - 1: assert rd_br.get(u, 0) == br_p_vec[c]
                else: assert rd_br.get(u, 0) == 0
            for c, u in enumerate(Cu):
                assert rd_br.get(u, 0) == -br_q_vec[c]
        p_list = []; q_list = []; w_list = []
        for (pv, qv), w in pair_w.items():
            p_list.append(list(pv)); q_list.append(list(qv)); w_list.append(w)
        if gi == ng - 1:
            p_list.append(list(br_p_vec)); q_list.append(list(br_q_vec)); w_list.append(1)
        Ps_w.append(p_list); Qs_w.append(q_list); Ws.append(w_list)

    def build_gray_bitmask(mat_list, w_list, u_list, n_bits, nr_mask):
        n_st = 1 << n_bits; nr = len(mat_list)
        cur = [sum(mat_list[r]) for r in range(nr)]
        out = [None] * n_st; prev = 0; om = 0
        b2o = [1 << u_list[c] for c in range(n_bits)]
        for step in range(n_st):
            g = step ^ (step >> 1)
            if step:
                bit = (g ^ prev).bit_length() - 1
                if (g >> bit) & 1: sgn = -2; om |= b2o[bit]
                else: sgn = 2; om &= ~b2o[bit]
                for r in range(nr): cur[r] += sgn * mat_list[r][bit]
            prev = g
            f = 0; ab = [0] * nr
            ms = [0] * n_lev; hi = 0
            for r in range(nr):
                v = cur[r]; av = -v if v < 0 else v
                ab[r] = av
                if av > t_thresh: f += w_list[r] * (av - t_thresh)
                if r < nr_mask:
                    hi += parity + (av - m_a if av > m_a else 0)
                    bit_r = 1 << r
                    for k in range(n_lev):
                        if av >= parity + ((k + 1) << 1): ms[k] |= bit_r
            out[step] = (f, ab, tuple(ms), hi, cur[-1], om)
        for r in range(nr):
            chk = mat_list[r][n_bits] + sum((-mat_list[r][c] if ((prev >> c) & 1) else mat_list[r][c]) for c in range(n_bits))
            assert chk == cur[r]
        return out

    z_per_g = [build_gray_bitmask(Ps_w[gi], Ws[gi], Z_ord, m_z - 1, len(Ws[gi]) - (1 if gi == ng - 1 else 0)) for gi in range(ng)]
    nz = 1 << (m_z - 1)
    hole_sign_last = br_p_vec[m_z - 1]
    assert hole_sign_last == 1 or hole_sign_last == -1
    Z = []
    for i in range(nz):
        fs = [z_per_g[gi][i][0] for gi in range(ng)]
        abs_l = [z_per_g[gi][i][1] for gi in range(ng)]
        ms_l = [z_per_g[gi][i][2] for gi in range(ng)]
        hi_l = [z_per_g[gi][i][3] for gi in range(ng)]
        pl = z_per_g[ng - 1][i][4]; om = z_per_g[0][i][5]
        Z.append((sum(fs), fs, abs_l, ms_l, hi_l, pl, pl - hole_sign_last, om))
    Z.sort(key=lambda x: -x[0])

    A_grps = []; A_grps3 = []; full_a_masks = []; tot_w_grp = []; w0_grp = []; diff_grp = []
    for gi in range(ng):
        nr_m = len(Ws[gi]) - (1 if gi == ng - 1 else 0)
        ag = build_gray_bitmask(Qs_w[gi], Ws[gi], Cg[gi], m_a - 1, nr_m)
        ag.sort(key=lambda x: -x[0])
        A_grps.append(ag)
        if n_lev == 3:
            A_grps3.append([(fa, ab_a, qm[0], qm[1], qm[2], ql, om_a) for fa, ab_a, qm, _, ql, om_a in ag])
        else:
            A_grps3.append(None)
        fm = 0
        for u in Cg[gi]: fm |= (1 << u)
        full_a_masks.append(fm)
        tot_w_grp.append(sum(Ws[gi]))
        w0 = Ws[gi][0] if nr_m > 0 else 1
        w0_grp.append(w0)
        diff_grp.append([(r, Ws[gi][r] - w0) for r in range(nr_m) if Ws[gi][r] != w0])
    full_z_mask = 0
    for u in Z_ord: full_z_mask |= (1 << u)
    full_all_mask = full_z_mask
    for fm in full_a_masks: full_all_mask |= fm

    all_b = sorted(set(unique_bs) | {-b for b in unique_bs})
    nb = len(all_b); abs_b = [b if b >= 0 else -b for b in all_b]
    max_fa = [A_grps[gi][0][0] for gi in range(ng)]
    sum_max_fa = sum(max_fa)
    g_const = [2 * tot_w_grp[gi] * t_thresh for gi in range(ng)]
    base_const = sum(g_const)
    suf_const = [0] * (ng + 1); suf_max_fa = [0] * (ng + 1)
    for gi in range(ng - 1, -1, -1):
        suf_const[gi] = suf_const[gi + 1] + g_const[gi]
        suf_max_fa[gi] = suf_max_fa[gi + 1] + max_fa[gi]

    bc = int.bit_count

    def eval_full_grp(fz, zp, pm, phi, ag_list, ag3, w_list, w0, diffs, gc):
        nr = len(w_list); best = -1; cnt = 0; mult = 0; rep = 0; chk = 0
        if ag3 is not None and not diffs:
            p0, p1, p2 = pm; w2 = w0 << 1
            for fa, ab_a, q0, q1, q2, _, om_a in ag3:
                if gc + 2 * (fz + fa) < best: break
                chk += 1
                val = w2 * (phi + ((bc(p0 | q0) + bc(p1 | q1) + bc(p2 | q2)) << 1))
                if val >= best:
                    zc = 0
                    for r in range(nr):
                        if zp[r] == ab_a[r]: zc += w2 if zp[r] == 0 else w0
                    if val > best: best = val; cnt = 2; mult = 2 << zc; rep = om_a
                    else: cnt += 2; mult += 2 << zc
        else:
            for fa, ab_a, qm, _, _, om_a in ag_list:
                if gc + 2 * (fz + fa) < best: break
                chk += 1
                s_base = phi
                for k in range(n_lev): s_base += bc(pm[k] | qm[k]) << 1
                s = w0 * s_base
                for r, dw in diffs:
                    p = zp[r]; q = ab_a[r]
                    s += dw * (p if p >= q else q)
                val = s << 1
                if val >= best:
                    zc = 0
                    for r in range(nr):
                        if zp[r] == ab_a[r]: w = w_list[r]; zc += (w << 1) if zp[r] == 0 else w
                    if val > best: best = val; cnt = 2; mult = 2 << zc; rep = om_a
                    else: cnt += 2; mult += 2 << zc
        return best, cnt, mult, rep, chk

    lb_b = [-1] * nb
    w_last = Ws[ng - 1]; nr_last = len(w_last) - 1; w0_last = w0_grp[ng - 1]; diff_last = diff_grp[ng - 1]
    for zi in range(min(8, nz)):
        _, fs, abs_l, ms_l, hi_l, p_last, p_br, _ = Z[zi]
        s_pre = 0
        for gi in range(ng - 1):
            zp = abs_l[gi]; pm = ms_l[gi]; phi = hi_l[gi]; w0 = w0_grp[gi]; diffs = diff_grp[gi]; bq = -1
            for _, ab_a, qm, _, _, _ in A_grps[gi][:8]:
                sb = phi
                for k in range(n_lev): sb += bc(pm[k] | qm[k]) << 1
                s = w0 * sb
                for r, dw in diffs: s += dw * (zp[r] if zp[r] >= ab_a[r] else ab_a[r])
                if (s << 1) > bq: bq = s << 1
            s_pre += bq
        zp_l = abs_l[ng - 1]; pm_l = ms_l[ng - 1]; phi_l = hi_l[ng - 1]
        for bi, bv in enumerate(all_b):
            bl = -1
            for _, ab_a, qm, _, q_last, _ in A_grps[ng - 1][:8]:
                sb = phi_l
                for k in range(n_lev): sb += bc(pm_l[k] | qm[k]) << 1
                s = w0_last * sb
                for r, dw in diff_last: s += dw * (zp_l[r] if zp_l[r] >= ab_a[r] else ab_a[r])
                base = s << 1
                v1 = base + abs(p_last + q_last) + abs(bv + p_br - q_last)
                v2 = base + abs(p_last - q_last) + abs(bv + p_br + q_last)
                vv = v1 if v1 >= v2 else v2
                if vv > bl: bl = vv
            if s_pre + bl > lb_b[bi]: lb_b[bi] = s_pre + bl

    best_b = [-1] * nb; cnt_b = [0] * nb; mult_b = [0] * nb; rep_b = [0] * nb
    z_chk = 0; ab_chk = 0; ag_last = A_grps[ng - 1]; fm_last = full_a_masks[ng - 1]; gc_last = g_const[ng - 1]
    for fz_tot, fs, abs_l, ms_l, hi_l, p_last, p_br, om_z in Z:
        ub_base = base_const + 2 * (fz_tot + sum_max_fa) + 1
        active_bi = [bi for bi in range(nb) if ub_base + abs_b[bi] >= lb_b[bi]]
        if not active_bi: break
        z_chk += 1
        s_pre = 0; c_pre = 1; mu_pre = 1; r_pre = om_z
        rem_fz = fz_tot
        pruned_mid = False
        for gi in range(ng - 1):
            mg, cg, mug, rg, ckg = eval_full_grp(fs[gi], abs_l[gi], ms_l[gi], hi_l[gi], A_grps[gi], A_grps3[gi], Ws[gi], w0_grp[gi], diff_grp[gi], g_const[gi])
            ab_chk += ckg; s_pre += mg; c_pre *= cg; mu_pre *= mug; r_pre |= rg
            rem_fz -= fs[gi]
            ub_rem = suf_const[gi + 1] + 2 * (rem_fz + suf_max_fa[gi + 1]) + 1
            active_bi = [bi for bi in active_bi if s_pre + ub_rem + abs_b[bi] >= lb_b[bi]]
            if not active_bi:
                pruned_mid = True; break
        if pruned_mid: continue

        zp_l = abs_l[ng - 1]; pm_l = ms_l[ng - 1]; phi_l = hi_l[ng - 1]; fz_l = fs[ng - 1]
        req_min = min(lb_b[bi] - s_pre - abs_b[bi] for bi in active_bi)
        for fa_l, ab_a, qm, _, q_last, om_a in ag_last:
            if gc_last + 2 * (fz_l + fa_l) + 1 < req_min: break
            ab_chk += 1
            sb = phi_l
            for k in range(n_lev): sb += bc(pm_l[k] | qm[k]) << 1
            s = w0_last * sb
            for r, dw in diff_last: s += dw * (zp_l[r] if zp_l[r] >= ab_a[r] else ab_a[r])
            base = s << 1
            t1a = p_last + q_last; a1a = -t1a if t1a < 0 else t1a; z1a = 1 if t1a == 0 else 0
            t2a = p_last - q_last; a2a = -t2a if t2a < 0 else t2a; z2a = 1 if t2a == 0 else 0
            zc = -1; changed = False
            for bi in active_bi:
                bv = all_b[bi]
                t1b = bv + p_br - q_last; a1b = -t1b if t1b < 0 else t1b
                v1 = s_pre + base + a1a + a1b
                if v1 >= lb_b[bi]:
                    if zc < 0:
                        zc = 0
                        for r in range(nr_last):
                            if zp_l[r] == ab_a[r]: w = w_last[r]; zc += (w << 1) if zp_l[r] == 0 else w
                    z1b = 1 if t1b == 0 else 0
                    if v1 > best_b[bi]:
                        best_b[bi] = v1; lb_b[bi] = v1; cnt_b[bi] = c_pre; mult_b[bi] = mu_pre << (zc + z1a + z1b); rep_b[bi] = r_pre | om_a; changed = True
                    elif v1 == best_b[bi]:
                        cnt_b[bi] += c_pre; mult_b[bi] += mu_pre << (zc + z1a + z1b)
                t2b = bv + p_br + q_last; a2b = -t2b if t2b < 0 else t2b
                v2 = s_pre + base + a2a + a2b
                if v2 >= lb_b[bi]:
                    if zc < 0:
                        zc = 0
                        for r in range(nr_last):
                            if zp_l[r] == ab_a[r]: w = w_last[r]; zc += (w << 1) if zp_l[r] == 0 else w
                    z2b = 1 if t2b == 0 else 0
                    if v2 > best_b[bi]:
                        best_b[bi] = v2; lb_b[bi] = v2; cnt_b[bi] = c_pre; mult_b[bi] = mu_pre << (zc + z2a + z2b); rep_b[bi] = r_pre | (om_a ^ fm_last); changed = True
                    elif v2 == best_b[bi]:
                        cnt_b[bi] += c_pre; mult_b[bi] += mu_pre << (zc + z2a + z2b)
            if changed:
                req_min = min(lb_b[bi] - s_pre - abs_b[bi] for bi in active_bi)

    b_to_idx = {b: bi for bi, b in enumerate(all_b)}
    res = {}
    for b in unique_bs:
        i0 = b_to_idx[b]; i1 = b_to_idx[-b]
        assert best_b[i0] >= 0 and best_b[i1] >= 0
        res[(b, 0)] = (best_b[i0], cnt_b[i0], mult_b[i0], rep_b[i0])
        res[(b, 1)] = (best_b[i1], cnt_b[i1], mult_b[i1], rep_b[i1] ^ full_all_mask)
    return res, u_hole, {
        "n_groups": ng, "m_z": m_z, "m_a": m_a, "parity": parity, "t_thresh": t_thresh,
        "collapsed_pairs_per_grp": [len(Ws[gi]) for gi in range(ng)],
        "z_checked": z_chk, "z_total_canon": nz, "ab_grp_checks": ab_chk,
    }


def exact_multilevel_hc_side(sp, top_csize, active_indices, D_hc, t_kgrp):
    """Unified exact solver for BOTH B (D_hc=5, 8-level bridge, L4_cat) and C (D_hc=5, 8-level bridge, L5_semi)!"""
    offs, cols, vals = sp
    k_top = len(top_csize); n_gr = len(offs) - 1
    n_levels = D_hc + 4
    K_by_sz = {}
    K_top_cat = []
    max_pow = 1 << (D_hc + 3)
    for u, s in enumerate(top_csize):
        if s > max_pow: K_top_cat.append(u)
        else: K_by_sz.setdefault(s, []).append(u)

    pm4_cnt = [0] * k_top
    for i in range(len(cols)):
        v = vals[i]
        if v == 4 or v == -4: pm4_cnt[cols[i]] += 1

    Sw = []; Nm = []
    for d in range(D_hc):
        sw_d = [u for u in K_by_sz[1 << (d + 2)] if pm4_cnt[u] >= 2]
        Sw.append(sw_d)
    sw0_set = set(Sw[0])
    k1_in_d0 = set()
    for q in range(n_gr):
        s_i = offs[q]; e_i = offs[q + 1]
        hit = False
        for i in range(s_i, e_i):
            if cols[i] in sw0_set: hit = True; break
        if hit:
            for i in range(s_i, e_i):
                u = cols[i]
                if top_csize[u] == 2: k1_in_d0.add(u)
    K1_norm = [u for u in K_by_sz[2] if u in k1_in_d0]
    K1_sw = [u for u in K_by_sz[2] if u not in k1_in_d0]
    Nm.append(K1_norm)
    for d in range(1, D_hc):
        sw_prev = set(Sw[d - 1])
        Nm.append([u for u in K_by_sz[1 << (d + 1)] if u not in sw_prev])
    sw_last = set(Sw[D_hc - 1])
    Z_norm = [u for u in K_by_sz[1 << (D_hc + 1)] if u not in sw_last]

    levels = [Nm[d] + Sw[d] for d in range(D_hc)]
    levels.append(Z_norm + K1_sw)
    levels.append(K_by_sz[1 << (D_hc + 2)])
    levels.append(K_by_sz[1 << (D_hc + 3)])
    levels.append(K_top_cat)
    assert sum(len(lv) for lv in levels) == k_top

    u_to_lv = [0] * k_top
    for lv, us in enumerate(levels):
        for u in us: u_to_lv[u] = lv

    Qs = [[] for _ in range(n_levels)]; Q_br = [[] for _ in range(n_levels)]
    z_empty = 0
    for q in range(n_gr):
        s_i = offs[q]; e_i = offs[q + 1]
        if s_i == e_i: z_empty += 1; continue
        mn = 99; mx = -1
        for i in range(s_i, e_i):
            lv = u_to_lv[cols[i]]
            if lv < mn: mn = lv
            if lv > mx: mx = lv
        if mn == mx: Qs[mn].append(q)
        else: Q_br[mn].append(q)
    assert z_empty == 0
    for lv in range(n_levels - 1): assert len(Q_br[lv]) == 1
    assert len(Q_br[n_levels - 1]) == 0
    qbrs = [Q_br[lv][0] for lv in range(n_levels - 1)]

    cz = 0
    for lv in range(n_levels):
        cz += (k_top - len(levels[lv])) * len(Qs[lv])
    for i in range(1, n_levels - 1):
        for lv in range(i): cz += len(levels[lv])

    ng = 1 << D_hc
    dk_rows = Qs[D_hc] + [qbrs[D_hc]]
    k1_sw_set = set(K1_sw)
    supp = {u: [] for u in K1_sw}
    for q in dk_rows:
        for i in range(offs[q], offs[q + 1]):
            u = cols[i]
            if u in k1_sw_set: supp[u].append(q)
    supp_map = {}
    for u in K1_sw:
        key = tuple(supp[u])
        supp_map.setdefault(key, []).append(u)
    assert len(supp_map) == ng
    C_groups = []; Q_groups = []
    for sp_k in sorted(supp_map.keys(), key=lambda s: s[0]):
        Q_groups.append(list(sp_k)); C_groups.append(supp_map[sp_k])
    assert sum(len(q) for q in Q_groups) == len(dk_rows)
    for gi in range(ng):
        for gj in range(ng):
            if gi != gj: cz += len(C_groups[gi]) * len(Q_groups[gj])

    act_pos = {u: idx for idx, u in enumerate(active_indices)}
    act_set = set(active_indices)

    n_br = n_levels - 1
    b_top = _gray_enum_bucket_weighted(sp, levels[n_levels - 1], Qs[n_levels - 1], qbrs, act_pos)
    b_m2 = _gray_enum_bucket_weighted(sp, levels[n_levels - 2], Qs[n_levels - 2], qbrs, act_pos)
    bk = _merge_buckets(b_m2, b_top, n_br - 1, n_br - 1, list(range(n_br - 1)), list(range(n_br - 1)))
    b_m3 = _gray_enum_bucket_weighted(sp, levels[n_levels - 3], Qs[n_levels - 3], qbrs[:n_br - 1], act_pos)
    bk = _merge_buckets(b_m3, bk, n_br - 2, n_br - 2, list(range(n_br - 2)), list(range(n_br - 2)))

    unique_bk = sorted({br[D_hc] for _, br in bk.keys()})
    dk_res, u_hk, dk_info = _exact_kgroup_paired(sp, Z_norm, C_groups, Q_groups, qbrs[D_hc], act_set, unique_bk, t_kgrp)
    rd_low = [_row_dict(sp, qbrs[d]) for d in range(D_hc)]
    for u in levels[D_hc]:
        if u != u_hk:
            for d in range(D_hc):
                assert rd_low[d].get(u, 0) == 0; cz += 1
    c_hk = [rd_low[d].get(u_hk, 0) for d in range(D_hc)]
    hk_bit = 1 << act_pos[u_hk]
    nbk = {}
    for (p_prev, br), (m_p, c_p, mu_p, r_p) in bk.items():
        for sh in (0, 1):
            mk, ck, muk, rk = dk_res[(br[D_hc], sh)]
            tot = m_p + mk; p = p_prev | (hk_bit if sh else 0)
            sg = -1 if sh else 1
            nbr = tuple(br[d] + sg * c_hk[d] for d in range(D_hc))
            ent = nbk.get((p, nbr))
            if ent is None or tot > ent[0]: nbk[(p, nbr)] = [tot, c_p * ck, mu_p * muk, r_p | rk]
            elif tot == ent[0]: ent[1] += c_p * ck; ent[2] += mu_p * muk
    bk = nbk

    hc_infos = []
    u_bs_counts = [len(unique_bk)]
    for d in range(D_hc - 1, -1, -1):
        ubs = sorted({br[d] for _, br in bk.keys()})
        u_bs_counts.append(len(ubs))
        hd_res, u_hd, hd_info = _exact_hadamard_cauchy_layer(sp, Nm[d], Sw[d], Qs[d], qbrs[d], act_set, ubs)
        hc_infos.append((d, hd_info))
        for u in levels[d]:
            if u != u_hd:
                for j in range(d):
                    assert rd_low[j].get(u, 0) == 0; cz += 1
        c_hd = [rd_low[j].get(u_hd, 0) for j in range(d)]
        hd_bit = 1 << act_pos[u_hd]
        if d > 0:
            nbk = {}
            for (p_prev, br), (m_p, c_p, mu_p, r_p) in bk.items():
                for sh in (0, 1):
                    md, cd, mud, rd_m = hd_res[(br[d], sh)]
                    tot = m_p + md; p = p_prev | (hd_bit if sh else 0)
                    sg = -1 if sh else 1
                    nbr = tuple(br[j] + sg * c_hd[j] for j in range(d))
                    ent = nbk.get((p, nbr))
                    if ent is None or tot > ent[0]: nbk[(p, nbr)] = [tot, c_p * cd, mu_p * mud, r_p | rd_m]
                    elif tot == ent[0]: ent[1] += c_p * cd; ent[2] += mu_p * mud
            bk = nbk
        else:
            n_act = 1 << len(active_indices)
            max_v = [-1] * n_act; cnt_v = [0] * n_act; mult_v = [0] * n_act; rep_m = [0] * n_act
            for (p_prev, br), (m_p, c_p, mu_p, r_p) in bk.items():
                for sh in (0, 1):
                    md, cd, mud, rd_m = hd_res[(br[0], sh)]
                    tot = m_p + md; p = p_prev | (hd_bit if sh else 0)
                    if tot > max_v[p]:
                        max_v[p] = tot; cnt_v[p] = c_p * cd; mult_v[p] = mu_p * mud; rep_m[p] = r_p | rd_m
                    elif tot == max_v[p]:
                        cnt_v[p] += c_p * cd; mult_v[p] += mu_p * mud

    hc_infos.reverse()
    info = {
        "bridge_levels": n_levels - 1,
        "hc_cascade_depth": D_hc,
        "k_levels": [len(lv) for lv in levels],
        "q_levels": [len(q) for q in Qs],
        "q_br": [1] * (n_levels - 1),
        "cross_zeros_proven": cz,
        "hc_layers": {f"d{d}": inf for d, inf in hc_infos},
        "kgroup_paired_layer": dk_info,
        "unique_bridge_vals_top_to_d0": u_bs_counts,
    }
    return max_v, cnt_v, mult_v, rep_m, info


# ==================== SIX BUILT-IN SELF-TESTS ====================
def _parse_small_newick(s, n):
    left = array.array("i"); right = array.array("i"); leaf = array.array("i")
    st = []; i = 0; ln = len(s)
    while i < ln:
        ch = s[i]
        if ch == "(": st.append(-1); i += 1
        elif ch in ",);":
            if ch == ")":
                rc = st.pop(); lc = st.pop(); assert st.pop() == -1
                nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); st.append(nid)
            i += 1
        else:
            j = i
            while j < ln and "0" <= s[j] <= "9": j += 1
            nid = len(left); left.append(-1); right.append(-1); leaf.append(int(s[i:j])); st.append(nid); i = j
    root = st[0]; order, size = verify_tree_axioms(root, left, right, leaf, n)
    return root, left, right, leaf, order, size


def _run_self_tests():
    # Self-test 1: 6-leaf double enumeration (1,024 layouts, crt = 3)
    rL6, lL6, riL6, lfL6, ordL6, _ = _parse_small_newick("((0,1),((2,3),(4,5)));", 6)
    rR6, lR6, riR6, lfR6, ordR6, _ = _parse_small_newick("(((0,2),4),((1,3),5));", 6)
    def small_H_and_lays(rL, lL, riL, lfL, ordL, rR, lR, riR, lfR, ordR, n, need_lays=True):
        intL = [u for u in ordL if lfL[u] == -1]; intR = [u for u in ordR if lfR[u] == -1]
        mL = [0] * len(lL); mR = [0] * len(lR)
        for u in ordL: mL[u] = (1 << lfL[u]) if lfL[u] != -1 else (mL[lL[u]] | mL[riL[u]])
        for u in ordR: mR[u] = (1 << lfR[u]) if lfR[u] != -1 else (mR[lR[u]] | mR[riR[u]])
        bc = int.bit_count
        H = [[bc(mL[lL[u]] & mR[lR[v]]) * bc(mL[riL[u]] & mR[riR[v]]) - bc(mL[lL[u]] & mR[riR[v]]) * bc(mL[riL[u]] & mR[lR[v]]) for v in intR] for u in intL]
        if not need_lays:
            return H, None, None
        def lays(root, left, right, leaf, ints):
            out = []
            for mk in range(1 << len(ints)):
                fl = bytearray(len(left))
                for bi, u in enumerate(ints):
                    if (mk >> bi) & 1: fl[u] = 1
                pi = []; st = [root]
                while st:
                    u = st.pop()
                    if leaf[u] != -1: pi.append(leaf[u])
                    elif fl[u]: st.append(left[u]); st.append(right[u])
                    else: st.append(right[u]); st.append(left[u])
                out.append((mk, pi))
            return out
        return H, lays(rL, lL, riL, lfL, intL), lays(rR, lR, riR, lfR, intR)
    H6, layL6, layR6 = small_H_and_lays(rL6, lL6, riL6, lfL6, ordL6, rR6, lR6, riR6, lfR6, ordR6, 6)
    min_inv6 = 10**9; max_g6 = -10**9
    for mL, pL in layL6:
        sx = [(-1 if ((mL >> i) & 1) else 1) for i in range(5)]
        for mR, pR in layR6:
            sy = [(-1 if ((mR >> j) & 1) else 1) for j in range(5)]
            inv = inversions_direct(pL, pR)
            g = sum(sx[i] * H6[i][j] * sy[j] for i in range(5) for j in range(5))
            assert 15 - 2 * inv == g
            if inv < min_inv6: min_inv6 = inv
            if g > max_g6: max_g6 = g
    assert min_inv6 == 3 and (15 - max_g6) // 2 == 3

    # Self-test 2: Published 8-leaf control (gamma(8) = 9, Billey-Konvalinka-Matsen 2017)
    rL8, lL8, riL8, lfL8, ordL8, _ = _parse_small_newick("(((0,1),(2,3)),((4,5),(6,7)));", 8)
    rR8, lR8, riR8, lfR8, ordR8, _ = _parse_small_newick("(((3,7),(4,1)),((2,5),(0,6)));", 8)
    H8, _, _ = small_H_and_lays(rL8, lL8, riL8, lfL8, ordL8, rR8, lR8, riR8, lfR8, ordR8, 8, need_lays=False)
    max_g8 = max(sum(abs(sum((-H8[i][j] if ((m >> i) & 1) else H8[i][j]) for i in range(7))) for j in range(7)) for m in range(128))
    assert max_g8 == 10 and (28 - max_g8) // 2 == 9

    # Self-test 3: Weighted _gray_enum_bucket_weighted + _merge_buckets vs direct 2^k on 15-leaf Cherry-Bridge
    rL15, lL15, riL15, lfL15, ordL15, szL15 = _parse_small_newick("((((0,2),(1,3)),((4,7),(5,6))),(((8,10),(9,11)),((12,14),13)));", 15)
    rR15, lR15, riR15, lfR15, ordR15, szR15 = _parse_small_newick("((((0,8),(4,12)),((1,13),(5,9))),(((2,10),(6,14)),((3,11),7)));", 15)
    topL15, frL15, grL15, row15 = split_top_graft(rL15, lL15, riL15, lfL15, szL15, 4, 15)
    topR15, frR15, grR15, col15 = split_top_graft(rR15, lR15, riR15, lfR15, szR15, 4, 15)
    spB15, _, _, _, cs15, _, _ = build_sparse_dual_csr(topL15, frL15, lL15, riL15, 4, frR15, grR15, lR15, riR15, lfR15, row15)
    K1_15 = [u for u in range(3) if cs15[u] == 2]; K2_15 = [u for u in range(3) if cs15[u] == 4]
    Q1_15 = []; Q2_15 = []; Qbr15 = []
    for q in range(11):
        ks = set(_row_dict(spB15, q).keys())
        h1 = any(u in ks for u in K1_15); h2 = any(u in ks for u in K2_15)
        if h1 and h2: Qbr15.append(q)
        elif h1: Q1_15.append(q)
        elif h2: Q2_15.append(q)
    assert len(Qbr15) == 1
    ap15 = {u: u for u in range(3)}
    m15 = _merge_buckets(_gray_enum_bucket_weighted(spB15, K1_15, Q1_15, Qbr15, ap15),
                         _gray_enum_bucket_weighted(spB15, K2_15, Q2_15, Qbr15, ap15), 0, 0, [], [])
    for mk in range(8):
        sx = [(-1 if ((mk >> i) & 1) else 1) for i in range(3)]
        tot = 0; zc = 0
        for q in range(11):
            s = sum(sx[u] * v for u, v in _row_dict(spB15, q).items())
            if s == 0: zc += 1
            else: tot += abs(s)
        assert m15[(mk, ())][:3] == [tot, 1, 1 << zc]

    # Self-test 4: Constant-Sign Dominance Hadamard-Cauchy (BOTH Case 1 & Case 2, plus Paley H_20!) vs FULL brute force!
    H16 = [[1]]
    while len(H16) < 16: H16 = [r + r for r in H16] + [r + [-x for x in r] for r in H16]
    for mat_H, m_n, q_sw in ((H16, 8, 3), (H16, 6, 4), (_H20, 7, 3)):
        nr_h = len(mat_H)
        rows_hc = []
        for r in range(nr_h):
            ks = []; vs = []
            for c in range(m_n):
                if not (r == nr_h - 1 and c == m_n - 1):
                    ks.append(c); vs.append(mat_H[r][c + 1])
            for j in range(q_sw):
                ks.append(m_n + j); vs.append(4)
            rows_hc.append((ks, vs))
        sp_hc = _to_csr(rows_hc)
        ubs = list(range(-5, 6))
        hc_res, u_h, _ = _exact_hadamard_cauchy_layer(sp_hc, list(range(m_n)), list(range(m_n, m_n + q_sw)), list(range(nr_h - 1)), nr_h - 1, {m_n - 1}, ubs)
        assert u_h == m_n - 1
        bf = {(b, sh): [-1, 0, 0] for b in ubs for sh in (0, 1)}
        tv = m_n + q_sw
        for mk in range(1 << tv):
            sh = (mk >> (m_n - 1)) & 1
            sg = [(-1 if ((mk >> c) & 1) else 1) for c in range(tv)]
            base = 0; zc = 0
            for r in range(nr_h - 1):
                s = sum(sg[u] * v for u, v in zip(*rows_hc[r]))
                if s == 0: zc += 1
                else: base += abs(s)
            s_br = sum(sg[u] * v for u, v in zip(*rows_hc[nr_h - 1]))
            for b in ubs:
                vbr = b + s_br; val = base + abs(vbr); zb = zc + (1 if vbr == 0 else 0)
                ent = bf[(b, sh)]
                if val > ent[0]: ent[0] = val; ent[1] = 1; ent[2] = 1 << zb
                elif val == ent[0]: ent[1] += 1; ent[2] += 1 << zb
        for key in bf: assert hc_res[key][:3] == tuple(bf[key])

    # Self-test 5: Bitmask-accelerated k-group separable +-paired (BOTH even (4,2) AND odd (5,3) parity!) vs FULL brute force!
    H8 = [[1]]
    while len(H8) < 8: H8 = [r + r for r in H8] + [r + [-x for x in r] for r in H8]
    for mz_t, ma_t, ng_t in ((4, 2, 3), (5, 3, 2)):
        rows_kg = []; q_grps = [[] for _ in range(ng_t)]
        tot_rows = ng_t * 2 * 3 * 2
        for gi in range(ng_t):
            for rep in range(2):
                for r in range(3):
                    for sgn_q in (1, -1):
                        idx = len(rows_kg); q_grps[gi].append(idx)
                        ks = []; vs = []
                        for c in range(mz_t):
                            if not (idx == tot_rows - 1 and c == mz_t - 1):
                                ks.append(c); vs.append(H8[(r + gi) & 7][(c % 7) + 1])
                        for c in range(ma_t):
                            ks.append(mz_t + gi * ma_t + c); vs.append(sgn_q * H8[(r + 2 * gi + 1) & 7][((c + 4) % 7) + 1])
                        rows_kg.append((ks, vs))
        sp_kg = _to_csr(rows_kg)
        ubs_k = list(range(-3, 4))
        c_grps = [list(range(mz_t + gi * ma_t, mz_t + (gi + 1) * ma_t)) for gi in range(ng_t)]
        kg_res, u_hk, _ = _exact_kgroup_paired(sp_kg, list(range(mz_t)), c_grps, q_grps, tot_rows - 1, {mz_t - 1}, ubs_k, 1)
        assert u_hk == mz_t - 1
        bfk = {(b, sh): [-1, 0, 0] for b in ubs_k for sh in (0, 1)}
        tv_k = mz_t + ng_t * ma_t
        for mk in range(1 << tv_k):
            sh = (mk >> (mz_t - 1)) & 1; sg = [(-1 if ((mk >> c) & 1) else 1) for c in range(tv_k)]
            base = 0; zc = 0
            for r in range(tot_rows - 1):
                s = sum(sg[u] * v for u, v in zip(*rows_kg[r]))
                if s == 0: zc += 1
                else: base += abs(s)
            s_br = sum(sg[u] * v for u, v in zip(*rows_kg[tot_rows - 1]))
            for b in ubs_k:
                vbr = b + s_br; val = base + abs(vbr); zb = zc + (1 if vbr == 0 else 0)
                ent = bfk[(b, sh)]
                if val > ent[0]: ent[0] = val; ent[1] = 1; ent[2] = 1 << zb
                elif val == ent[0]: ent[1] += 1; ent[2] += 1 << zb
        for key in bfk: assert kg_res[key][:3] == tuple(bfk[key])

    # Self-test 6: 255-leaf (16x16-1) CSR sparse dual block vs full 254x254 H AND Fenwick vs direct O(n^2) inversions!
    def mk_bal(xs):
        if len(xs) == 1: return str(xs[0])
        m = len(xs) >> 1; return "(" + mk_bal(xs[:m]) + "," + mk_bal(xs[m:]) + ")"
    L255 = mk_bal([mk_bal([r * 16 + c for c in range(16 - (1 if r == 15 else 0))]) for r in range(16)]) + ";"
    R255 = mk_bal([mk_bal([r * 16 + c for r in range(16 - (1 if c == 15 else 0))]) for c in range(16)]) + ";"
    rL2, lL2, riL2, lfL2, ordL2, szL2 = _parse_small_newick(L255, 255)
    rR2, lR2, riR2, lfR2, ordR2, szR2 = _parse_small_newick(R255, 255)
    topL2, frL2, grL2, row2 = split_top_graft(rL2, lL2, riL2, lfL2, szL2, 16, 255)
    topR2, frR2, grR2, col2 = split_top_graft(rR2, lR2, riR2, lfR2, szR2, 16, 255)
    spB2, _, _, _, _, _, _ = build_sparse_dual_csr(topL2, frL2, lL2, riL2, 16, frR2, grR2, lR2, riR2, lfR2, row2)
    spC2, _, _, _, _, _, _ = build_sparse_dual_csr(topR2, frR2, lR2, riR2, 16, frL2, grL2, lL2, riL2, lfL2, col2)
    H255, _, _ = small_H_and_lays(rL2, lL2, riL2, lfL2, ordL2, rR2, lR2, riR2, lfR2, ordR2, 255, need_lays=False)
    intL2 = [u for u in ordL2 if lfL2[u] == -1]; intR2 = [u for u in ordR2 if lfR2[u] == -1]
    pL2 = {u: i for i, u in enumerate(intL2)}; pR2 = {v: j for j, v in enumerate(intR2)}
    for qi, q in enumerate(grR2):
        rd = _row_dict(spB2, qi)
        for ui, u in enumerate(topL2): assert H255[pL2[u]][pR2[q]] == rd.get(ui, 0)
    for pi, p in enumerate(grL2):
        rd = _row_dict(spC2, pi)
        for vi, v in enumerate(topR2): assert H255[pL2[p]][pR2[v]] == rd.get(vi, 0)
    for p in grL2:
        for q in grR2: assert H255[pL2[p]][pR2[q]] == 0
    piA2 = [(37 * i + 11) % 255 for i in range(255)]; piB2 = [(73 * i + 5) % 255 for i in range(255)]
    assert inversions_fenwick(piA2, piB2) == inversions_direct(piA2, piB2)

    return {
        "n6_grid_bruteforce_crt": 3,
        "n8_published_control_crt": 9,
        "n15_weighted_gray_bridge_exact": True,
        "h16_and_paley20_hc_vs_bruteforce_exact": True,
        "kgroup_even_and_odd_bitmask_vs_bruteforce_exact": True,
        "n255_sparse_dual_vs_full_H_and_fenwick_exact": True,
    }


def main():
    st_res = _run_self_tests()

    (rL, lL, riL, lfL), (rR, lR, riR, lfR) = build_witness_trees()
    ordL, szL = verify_tree_axioms(rL, lL, riL, lfL, N_LEAVES)
    ordR, szR = verify_tree_axioms(rR, lR, riR, lfR, N_LEAVES)
    hL_nwk, nL_bytes = hash_canonical_newick(rL, lL, riL, lfL)
    hR_nwk, nR_bytes = hash_canonical_newick(rR, lR, riR, lfR)

    topL, frL, grL, row_of = split_top_graft(rL, lL, riL, lfL, szL, C_DIM, N_LEAVES)
    topR, frR, grR, col_of = split_top_graft(rR, lR, riR, lfR, szR, R_DIM, N_LEAVES)
    assert len(topL) == R_DIM - 1 and len(frL) == R_DIM and len(grL) == N_LEAVES - R_DIM
    assert len(topR) == C_DIM - 1 and len(frR) == C_DIM and len(grR) == N_LEAVES - C_DIM

    # Exact set-theoretic proof of ALL 1,714,965,711,105 graft-graft zeros!
    seen = bytearray(R_DIM * C_DIM)
    for x in range(N_LEAVES):
        idx = row_of[x] * C_DIM + col_of[x]
        assert seen[idx] == 0; seen[idx] = 1
    vacant = [(r, c) for r in range(R_DIM) for c in range(C_DIM) if seen[r * C_DIM + c] == 0]
    assert len(vacant) == 1
    hr, hc = vacant[0]

    spB, topL_lrm, topL_rrm, topL_urm, topL_csize, nzB, same_col = build_sparse_dual_csr(
        topL, frL, lL, riL, R_DIM, frR, grR, lR, riR, lfR, row_of
    )
    spC, topR_lcm, topR_rcm, topR_ucm, topR_csize, nzC, same_row = build_sparse_dual_csr(
        topR, frR, lR, riR, C_DIM, frL, grL, lL, riL, lfL, col_of
    )

    # Exact A (1,023 x 1,279): verify active support & rank-1 entries via BOTH grid occupancy AND full 1,310,719-bit leaf bitmasks!
    kL = len(topL); kR = len(topR); ngL = len(grL); ngR = len(grR)
    bc = int.bit_count
    actL = [ui for ui in range(kL) if (topL_urm[ui] >> hr) & 1]
    actR = [vi for vi in range(kR) if (topR_ucm[vi] >> hc) & 1]
    assert len(actL) == 11 and len(actR) == 11

    A_act = [[0] * len(actR) for _ in range(len(actL))]
    a_zeros = 0; off_pairs = 0
    actL_pos = {u: i for i, u in enumerate(actL)}
    actR_pos = {v: j for j, v in enumerate(actR)}
    for ui in range(kL):
        ra = topL_lrm[ui]; rb = topL_rrm[ui]
        na = bc(ra); nb = bc(rb); ha = (ra >> hr) & 1; hb = (rb >> hr) & 1
        inL = ui in actL_pos
        if inL: piL_idx = actL_pos[ui]
        for vi in range(kR):
            cc = topR_lcm[vi]; cd = topR_rcm[vi]
            nc = bc(cc); nd = bc(cd); hci = (cc >> hc) & 1; hdi = (cd >> hc) & 1
            ac = na * nc - (ha & hci); bd = nb * nd - (hb & hdi)
            ad = na * nd - (ha & hdi); bcv = nb * nc - (hb & hci)
            det = ac * bd - ad * bcv
            off_pairs += ac * bd + ad * bcv
            if inL and vi in actR_pos:
                A_act[piL_idx][actR_pos[vi]] = det
            else:
                assert det == 0; a_zeros += 1
    pairs = (N_LEAVES * (N_LEAVES - 1)) // 2
    assert same_row + same_col + off_pairs == pairs

    # Cross-check ALL 11 x 11 = 121 active entries of A via FULL 1,310,719-bit leaf bitmasks (O(N) bytearray -> int)!
    n_bytes_mask = (N_LEAVES + 7) >> 3
    def leaf_bitmask_of_node(u, left, right, leaf):
        buf = bytearray(n_bytes_mask); st = [u]
        while st:
            x = st.pop(); lf = leaf[x]
            if lf != -1: buf[lf >> 3] |= 1 << (lf & 7)
            else: st.append(left[x]); st.append(right[x])
        return int.from_bytes(buf, "little")
    lmL_act = [(leaf_bitmask_of_node(lL[topL[ui]], lL, riL, lfL), leaf_bitmask_of_node(riL[topL[ui]], lL, riL, lfL)) for ui in actL]
    lmR_act = [(leaf_bitmask_of_node(lR[topR[vi]], lR, riR, lfR), leaf_bitmask_of_node(riR[topR[vi]], lR, riR, lfR)) for vi in actR]
    for i in range(len(actL)):
        au, bu = lmL_act[i]
        for j in range(len(actR)):
            cv, dv = lmR_act[j]
            assert A_act[i][j] == bc(au & cv) * bc(bu & dv) - bc(au & dv) * bc(bu & cv)
    del lmL_act, lmR_act

    # Exact certification of B (D_hc=5, 8-level bridge, L4_cat) and C (D_hc=5, 8-level bridge, L5_semi)!
    maxB, cntB, multB, repX, infoB = exact_multilevel_hc_side(spB, topL_csize, actL, 5, 2)
    maxC, cntC, multC, repY, infoC = exact_multilevel_hc_side(spC, topR_csize, actR, 5, 3)

    # Exact lossless rank-1 grouped (sx, sy) combination over ALL 2,048 x 2,048 active top-top states!
    nL = 1 << len(actL); nR = 1 << len(actR)
    u0 = [(i, j) for i in range(len(actL)) for j in range(len(actR)) if A_act[i][j] == -1 or A_act[i][j] == 1]
    assert len(u0) >= 1
    i0, j0 = u0[0]; s0 = A_act[i0][j0]
    wL = [s0 * A_act[i][j0] for i in range(len(actL))]
    wR = [s0 * A_act[i0][j] for j in range(len(actR))]
    for i in range(len(actL)):
        for j in range(len(actR)):
            assert A_act[i][j] == s0 * wL[i] * wR[j]

    grpL = {}
    for pL in range(nL):
        sx = sum((-wL[i] if ((pL >> i) & 1) else wL[i]) for i in range(len(actL)))
        mb = maxB[pL]; ent = grpL.get(sx)
        if ent is None or mb > ent[0]: grpL[sx] = [mb, cntB[pL], multB[pL], pL]
        elif mb == ent[0]: ent[1] += cntB[pL]; ent[2] += multB[pL]
    grpR = {}
    for pR in range(nR):
        sy = sum((-wR[j] if ((pR >> j) & 1) else wR[j]) for j in range(len(actR)))
        mc = maxC[pR]; ent = grpR.get(sy)
        if ent is None or mc > ent[0]: grpR[sy] = [mc, cntC[pR], multC[pR], pR]
        elif mc == ent[0]: ent[1] += cntC[pR]; ent[2] += multC[pR]

    maxG = -10**18; ties = 0; total_min = 0; best_pL = 0; best_pR = 0
    for sx, (mb, cb, mub, pL) in grpL.items():
        sl = s0 * sx
        for sy, (mc, cc, muc, pR) in grpR.items():
            G = sl * sy + mb + mc
            if G > maxG:
                maxG = G; ties = cb * cc; total_min = mub * muc; best_pL = pL; best_pR = pR
            elif G == maxG:
                ties += cb * cc; total_min += mub * muc

    assert (pairs - maxG) % 2 == 0
    crt = (pairs - maxG) // 2
    assert maxG == EXPECTED_MAX_G and crt == EXPECTED_CRT

    # Constructive attainment check: reconstruct (s*, t*), verify (s*)^T H t* == maxG, materialize (piL, piR), check 2,621,437 clades & Fenwick!
    xm = repX[best_pL]; ym = repY[best_pR]
    sx = [(-1 if ((xm >> ui) & 1) else 1) for ui in range(kL)]
    sy = [(-1 if ((ym >> vi) & 1) else 1) for vi in range(kR)]
    dot_A = sum(sx[actL[i]] * A_act[i][j] * sy[actR[j]] for i in range(len(actL)) for j in range(len(actR)))
    offsB, colsB, valsB = spB
    sg_R = array.array("b", [0]) * ngR; sum_B = 0
    for qi in range(ngR):
        s = 0
        for i in range(offsB[qi], offsB[qi + 1]): s += sx[colsB[i]] * valsB[i]
        sg_R[qi] = 1 if s >= 0 else -1
        sum_B += s if s >= 0 else -s
    offsC, colsC, valsC = spC
    sg_L = array.array("b", [0]) * ngL; sum_C = 0
    for pi in range(ngL):
        s = 0
        for i in range(offsC[pi], offsC[pi + 1]): s += sy[colsC[i]] * valsC[i]
        sg_L[pi] = 1 if s >= 0 else -1
        sum_C += s if s >= 0 else -s
    assert dot_A + sum_B + sum_C == maxG

    def build_pi(root, left, right, leaf, top_nodes, gr_nodes, s_top, s_gr):
        flip = bytearray(len(left))
        for idx, u in enumerate(top_nodes):
            if s_top[idx] == -1: flip[u] = 1
        for idx, u in enumerate(gr_nodes):
            if s_gr[idx] == -1: flip[u] = 1
        pi = array.array("i"); st = [root]
        while st:
            u = st.pop(); lf = leaf[u]
            if lf != -1: pi.append(lf)
            elif flip[u]: st.append(left[u]); st.append(right[u])
            else: st.append(right[u]); st.append(left[u])
        return pi

    piL = build_pi(rL, lL, riL, lfL, topL, grL, sx, sg_L)
    piR = build_pi(rR, lR, riR, lfR, topR, grR, sy, sg_R)
    check_clades(piL, ordL, lL, riL, lfL, szL, N_LEAVES)
    check_clades(piR, ordR, lR, riR, lfR, szR, N_LEAVES)
    inv_crt = inversions_fenwick(piL, piR)
    assert inv_crt == crt
    h_piL = hash_perm(piL); h_piR = hash_perm(piR)

    tm_str = str(total_min)
    record = {
        "n": N_LEAVES,
        "prime_form": "5 * 2^18 - 1 = 1,310,719",
        "grid": "1024x1280",
        "vacant_cells": 1,
        "vacant_coord": [hr, hc],
        "matching": "identity (0..1310718)",
        "left_newick_bytes": nL_bytes,
        "right_newick_bytes": nR_bytes,
        "left_newick_sha256": hL_nwk,
        "right_newick_sha256": hR_nwk,
        "attaining_pi_L_sha256": h_piL,
        "attaining_pi_R_sha256": h_piR,
        "witness_spec": {
            "d5_b_p_hex": D5_B_P_HEX,
            "d5_b_q_hex": D5_B_Q_HEX,
            "d5_c_p_hex": D5_C_P_HEX,
            "d5_c_q_hex": D5_C_Q_HEX,
            "l8_b_spec": L8_B_SPEC,
            "l8_b_hole": L8_B_HOLE,
            "l8_c_spec": L8_C_SPEC,
            "l8_c_hole": L8_C_HOLE,
            "attaining_top_mask_L_hex": format(xm, "x"),
            "attaining_top_mask_R_hex": format(ym, "x"),
        },
        "pairs": pairs,
        "same_row_pairs": same_row,
        "same_col_pairs": same_col,
        "off_grid_pairs": off_pairs,
        "max_signed_agreement": maxG,
        "exact_crt": crt,
        "graft_zero_entries_proven": ngL * ngR,
        "sparse_nonzeros_B": nzB,
        "sparse_nonzeros_C": nzC,
        "active_top_block_dims": [len(actL), len(actR)],
        "a_outside_zeros_verified": a_zeros,
        "bridge_5hc_B": infoB,
        "bridge_5hc_C": infoC,
        "top_sign_pairs_certified": 1 << (kL + kR),
        "minimizing_top_sign_pairs": ties,
        "minimizing_complete_layout_pairs_digits": len(tm_str),
        "minimizing_complete_layout_pairs_sha256": hashlib.sha256(tm_str.encode()).hexdigest(),
        "minimizing_complete_layout_pairs_prefix": tm_str[:40],
        "minimizing_complete_layout_pairs_suffix": tm_str[-20:],
        "fenwick_recount_crossings": inv_crt,
        "self_tests": st_res,
    }
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps({"interval": [str(crt), str(crt)]}))


if __name__ == "__main__":
    main()
