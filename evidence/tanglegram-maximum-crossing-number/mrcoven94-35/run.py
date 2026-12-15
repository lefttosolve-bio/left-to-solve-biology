#!/usr/bin/env python3
"""
Exact pure-integer verifier for a 2,367,487-leaf rooted binary tanglegram on the prime
n = 17^2 * 2^13 - 1 = 2,367,487 = 1,088 x 2,176 - 1, proving:

    crt(T) = 1,401,238,959,917   (gamma(2,367,487) >= 1,401,238,959,917)

Historic triple breakthrough:
  1. First certified prime tanglegram past TWO MILLION leaves (n = 2,367,487).
  2. First certified tanglegram past ONE TRILLION crossings (> 1.401 trillion!).
  3. First certified tanglegram achieving FIVE NINES (>= 99.99900%) on ALL THREE ceilings simultaneously:
       - 99.999391% of exact universal ceiling (1,401,247,490,048; gap = 6.09 ppm),
       - 99.999349% of C(n,2)/2, and
       - 99.999307% of n^2/4!

Certifies ALL 2^3,262 ~= 9.1169e981 top-sign pairs across ALL 2^4,734,972 ordered layout pairs using:
  - Exact set-theoretic graft-graft zero proof (5,597,269,585,089 zeros) + dual-verified CSR sparse A, B, C
  - Exact 6-Level (B) and 7-Level (C) Bridge Factorizations anchored by balanced 17-leaf top trees T_17
  - Exact Paley Type-I H_68 x H_{2^k} Constant-Sign Dominance Hadamard-Cauchy Cascades (5 levels on B, 6 on C)
  - Exact Mixed-Parity (11 odd, 6 even) 5-OR Bitmask-Accelerated k-Group +-Paired Certification (32-grp B, 64-grp C)
  - Exact density-sorted sparse incremental 16-split reflected Gray code over collapsed T_17 patterns (57 on B, 59 on C)
  - Constructive attainment check, clade contiguity on all 4,734,973 clades, exact Fenwick recount,
    and canonical streaming SHA-256 hashes of (left_newick, right_newick, attaining_pi_L, attaining_pi_R).

Pure Python 3.12 standard library (array, gc, hashlib, json, sys) ONLY; zero floats; zero '/'; rejects -O/-OO.
"""
if not __debug__:
    raise SystemExit(1)

import array
import gc
import hashlib
import json
import sys

sys.set_int_max_str_digits(800000)

N_LEAVES = 2367487
R_DIM = 1088
C_DIM = 2176
EXPECTED_CRT = 1401238959917
EXPECTED_MAX_G = 18244007

# Compact exact witness specification (packed k-group sign bits + stratified T_17 MILP multiplicities)
D5_B_P_HEX = '2c11945af3b38ccc4d9efaa57a15c149bb9055e9572a29d363f3235fda8ad14a3fb8bb59fa70f4374832a6187b4106f11344fbc9a714b3dbc8d5e077ed5121df360d2fbb1b03cb41b07cfc0ee7f3fa011dcc4b65b99dbcf9f2f8cdd62376c0ac52ad3637d0397b86bc4ed5a829e694288658bb6b6c5aa2a3b3eef20ee311fc3bff29bc8f5b85cb6b7a2bd3a843ce276ceb41faf77e2ddb25bed133750afebd683ef3db3a049b3e602935ecf1dc0381f6f7cef5dd75c1d3fd61ec3a0341d0200408a61d79a953357625ab0b9002ed9e3d9022b093e7463cbe688c3fb780c7a9a61005f0b72d0eb7119ead85f28e97a4967beaa04a8aee2c1558dca609046af251344bfd6a5092170bd7df07ae2347476444d281aa5b382c7f6c603e061f92c5394c425eecd33f3bf725dec310a5d6390c6063dff79f6ebd687f0e7a7cc70c20f0c73c380102626bd2f08371f01f92da4b92708e487f83c4df543871b12fe8391368eac8fd022a0d1c5f2454144a0abba2e25db8045d14a70761cf47a4391350905dba1a5aa469feab9e7940b4d659c9acd43380e9db8d9296f58f2df04095839d8a09709731116312c53db417db848577834eacf4ac25c49d19e41ab1c67ceffb04b1efdb6dd1c684f7d265c78cc358aac071f33974011b3131a4339ebcc817f5853439ab92485ce908e3157490e2654be196a40b674d5ce8997a6f80b994336fdab8fcc98e9e787042ecad00019e1b18ac964ce9f28e771fb148abea2f1cc62ea6ebc3ec41e469e8e5885323397f228be7cdad59c0d8eae6839773e1cc7f7b7cbb97dfcf52532683a7b75e3bce45f22035ea426bc805b9994dc84d6e34fbe67d5779c73e18feb9998d7653e97ada5d8966d73249d70c8f04188aabf3bd1418026e2bcfd8f7d1a1699adc51fcd55805e79ac38f51cb8a18c226a463f43cea4d2d84d0866bd9695292ab582711490dab19f85297ddb586da2a63a75611b3884248a5b60dfa3df306e0d0952822032d0355f040a1916031f8b2444722bde1a7263ced66cc818161ac58b7aa0f5b2df4f00d3e6482a4184896d3985b7a576dd38ea61874b4b2663a7d8247fb0f2cffd90a1e876dbbdace255bd493d9a16472358c49d8281e55d241028bd92f217ee7ebd6a6a007cb4943780edf1013932bdd83f5c026700ca77c1e9053c69c340d7206b748b2cabc20690c564de79eafc187825b9f4aaf416b996088234601b8e06fb2a0b48d7b2190347e983a1c12a9279df9852a42868be2b1a90149a9e4832d5c5a2f4d8c478c4f6b31404c0013e76eb47d7625a12b54385c8487813300721f2864c5543333800759ed2d5fe5ea0863e365892cd7046234898fa750258255e344fcab396734918e5949e639787b404df8d6d07811d29e042168c884bfaf89b027286b56f0e437ef853d09a8c67a9e5952329afb0645ae9a04b753474c7a5a1a15de67775abb2c97d7d69111fc72b298788e3fa5edf076afcfe7613bad30b0660eef508cf31c3f195460956a99872990a52c0c0c9223762fcb8731b5b4de6e2c56b678a1ce6c999a260224b9778b0cd8c65f4b9f623b5836b967e783deadb763b2576bb938eb8f62c75ea3aca8a62d7b39b31e79b64f65e1a94d328ffb27933ef6500bb3a915327a1e387ad5a8a07075118493c97bed88f9e2eca8da9d359f6b8b80aa92f8c4e17885cc4b8ae04e53959b4212fd576250bd746f847507a3f2ad1360d4bd4dd8d7884bf6d3dab90978923bc96b1594e2e4a63c57773c4936a9f4ffb19716728fc2068cb21fb43f5a8b0a41136a424e16691dc8076f4daa0d8d4fcf228e3386ebce4f0f177931468d64aa3db87a961ca8afaff24d4aa5ed1eafff35a9eae370afb05483740760dd74167156e5cd647ec92f7f2ef20dd365bab5534f7b1231d38e8460b1d8a80af8965f2330f9dd9ff879e34ee2e3fb75bab81ea2f7431bfef4155e79d683857eeb9461a83012d6fc9770978bb14ec34664fb125db30b157be5398d80029d115a4e7d5b810eaf809d7c409b53c9c6e477cb306ea09669ffb000e72ba5edff9d87c41456442f0d4c7473f025a474578470f6f74ef67de21362597c454717b77949b4dd9e95e783529b82e9df5373b567012e07058b61b80b19b6ec550c55466edebeee69d890c87d5ee32dbad8f8aa5ffe096a54a864b46299bea17c5e6db1c4ce59b7f1fdd6b0d9ba3dc9024d826ebae03d019cdef7a8bdea441b629f62ea583fd1b53fe5419abf778f723f7f3b173c5f6278606e6377b848d0715003400fc6139059057a3c4d7474efe2d6c038ff95a44ed0367a22ac424082af98ca690b253e08baab7df43ff83403a702d86cf5beacce3fa1a59c54efb4fa6fcf07c7c1decaa7c7b13f364ee46b7fb04d80373cfec1251228f6ecc07a1aed1b22bce197b5148855b73305ee40515866bbb25ef4ca0de577ededeb4fe0a500096e34c45d66842fe844d4d260143a98a22fb512df750f38970df20dc81d830f81226a4d7bf89fc4f67337feedd3253afa691bddb7078fe3cf96f0c052fa1db57067cdc5f78aadef8ada5b0911ae3f01aae586feca704165f01d4a1de5259d3d4a5464793df847fd42eafafa9836fd08a3f0e4499c059b7938b6c398504ed55cf5a1bac52e7f39cf77ae60cdd8dd21e5ef0ca0e359fee0ed8b712bb98894befc8b3b8c950ef15eda427eb433bd54c022627459cd1e9a9157f4ce3bd70d4fdbc436b221876d512da4917e78ff678c9b76b0bda759e580ae44358fc642fdd6bd65cfb516159807a59ff9b550fd847859920c871ba06d3456708dcb90998cedd9d53f0ec631396875f8e1cee2370d3ca07be923b1e6ceae0b988895bab4423dbbf93c642a88be3c8ecb1210c889daa00bffebbdbdb38455b36129cfff020a808c1602a90e6b2ba5a288ce9dbef854af3f0537c1525f5de9d5c914a267ee9b14ae6d4f201937d7b4a59f1c9e30cf2bb7890753c9258dfdbda5504dea9da30a98a20c16c2c568c2ffe1380aaa6daad2a16c81b09c6a2da0962a0e0b54ad34b84972c961848aa3f059149a38ec9c3e8edda3ffcf9dbd1a4101e618d55cbad13cb174a259cb9f0938b31f2fa4d827806cd9daf529b5aedf8f3cad0943ddf2eb1c93a0f89e6d845fbaa969532bb98a32f7245e5c7af7681669aeb83e1baf4f321bdcd412943665d0876e0d48dc15e8bfea65952227a9cd8ff3cb8f75a8a8a16fd75526ba57b05f198a3629d7f7a44fdd53f60ba93859368a9135a7793c6da9925d159dd3bd37fe8ef917c151ea248a92c49831475b6802552e891440a783fcf16b83dd4364d17838024c326602856c2c2f7087b408295964d64606beb68448da30711f6062e90b646dc5cc7983a17fcb8d0c716eaf5fe64fd5d830a0cd57f5f24d565acdf043366556035dc14a7463f7e56f790027a5d24ca3f3cff2642cb7cdaf3bdbb5f7a9d0bc8445fd4a60e71d3d1d2d6933541dd094e8eeec1a8ff505c02b637b437f8997a2c7b37938f3d88dd2c888ed564696655ae4da2a875974f96657162191b4f679dfe8501c517642673f14ab6d3eb381a4fcbf175a0fc289d002869d14491bfd6c7f3ec8bcafe2f50ed6b5ced8c80a6013c110630acfc1a4305f55d10c54208aaa4f1ce146abf88757b7d8da6830fc5f986f6908b0017d389527e6fa317449db82c9c1c6280257b72babb651fdd8b2fc6af70b9c8927a2688b6cf5945f7453b464922d1a6596827926311320bddfb357a0ee113a317cec35b86688a26647dfab54f211c265bf54e052a0a7c1ef3d4a038cd62e049f6d50db1c0131184ae6c977680f73c4e0020585752c400c2467c3dfc5619d4087fa1c9836b8ee63edab9e70174a6f1cdba7cafb511c1449d5b38d0a4d83a58caf07251b996cffaa04333c605ea6d431cc6ea3c090d4eb891651e1f583d3950f9e7464a99d47b9fdb33c5ed066c59b17cace2ec5630bc85731'
D5_B_Q_HEX = 'f4db5eb8602705357662dd5c834d41c536951e2bf8cef3dc5ee34b2065ea11b93b2230de394eabb478766d92421bf35f7c9d44b385ebe499b9f66ebc3806d26971e1f6e4bac239b4415d339774f030c132f16a9d6a1ddf761536ffe9fc390bea88f579861e6540897374db38cbc64cc7f77a081524096f8b9a52148ca3f807baa9853c2fb3413050aa12dec9befd9a1857b9f74586d6bf0685e959b3aa01938307cf9bd59e2bcdb485d43e0164ae0dc18aeb43025e3fb8776bdae772c4cecb4c19fe726c54f0dd636d9f45dd2a79e4c6fa11ededae0dc9c90530283ddc72b3bab7366179f7dacbf2af2b79abfb875fde214daea12921d55c952b98496c73f32001f8558350b2658270079e96fe0d6f9ac12147b110c0323d16fc755664483f43f64190c405ba7354317ebda10c9204f342dc32bb0f6118b285aabb835a22f991eef574d61646ad1ba3679d7fc2b8cdb00ed43db933d8fa229be33eaa3432f18a0e80771b680c92674d0aced69edda0b390dfe24032095b72912719ea79a8561b0048b0224d9b8a94755f8a8d425ba1134739def702fc1590ba76c5c633ec69d2f9f36e01c7d75ae63a37cada1be8b58c95732dbc77b9a2095d20ab01edeae3acdd87d09b3080a9b8462d9fb603a2ec3f15e7340a1f6409d4297b112bbeba311864c899a9ddd6c0014c3e9c88dcfd7ee91e33d501056ea7d85924ab8710eb960dc9e4b6e10c7b824d943df1c59f691ec39f923570872ba3f075ab53eb1047702a71b3a1e0b880b8724def7042947a4999ade6076ff3eae46b84fa353d8c4640768c50bbe67dda334d1536fb8d56d19949173ca180a31e95c6026d3501a94d6fec34dc3c46368febf91ca045486878c91fc6ade0844aada55051bb00a5d9df31c0971b79f1fb4970782e4923df7f3bcd2555f7001860b58c504e3199260d07d992e3b996d291d86c2797dfc4bf98a35c2d627a812bae0fb130cd2444d4e0788c276ac957d1df09d47a2fe804e62592d30bede729668dec04d646dfb4f8daed2d3fe542ea6840725feb4eb89a974d5aa0f4b840fd3970c743b873b712d815c498bfbe2c81e7876c2b716a246d208cc7da26358333da7bb18dee1cd5e4d511af4ea52bc706e15adc4ff0b03f96507a880998e5397ab7a9c445e4b354bf14370f5f1913305ce8c8a8f79e20d83d045582ac998bf270af9902296644dba9f0487382bb6436de4e2132c97f859bcc91461b48581d5cc12944ef9a149f37d70e7292038535ca37af3eb0aa3a61b77f42a4e2e2409bf47b43518bbf69b72be188d230b071ee1116c8acfb41a153a6d56a55ef3403fbdb33665f3b07f653fd89ca1e7a956d980f2db46fe7de160205d4755b36cfd0e2ead2f17b71b4b6b87801c56dc11e7d624ce32b1fb6923625d652ae9f803ce6188d6afd946aa33bd2c0d60d3ccae971b93d1c196b6bc954ea58e61811f77ffa1d8424623094fd049d31874bf0a04b39f5842dde713a70ec04aa29469cb5a8ca811e6444c1375445929d97c86a4344fc3f5c22dfb9c0ce0496afa8290addc8e4f7b32de4b6c9376c75bff4635dc4fd7c917ace12a2d51e1058980caab910b2f171680701699ab80d81ede742797d77e39d35bfe22c3fdb26289d16b9f11da558c7e00f0ab96a2d15fea04eafac9431d7aff96e64f6ff4b97327891cd44393b088cb1eebd825e0690ae8bb4ab4c5d4d2859cee207021bf9653bb3223e246cac0e4878b3f6a3e560df2b5bf28b1baf9258f71ac7451151d1209924188bda58d6b15ed859f28c4367e28354f7368727c14cfa6b94c8b413c487b811d0211ee07f58f2d988b1e15c5a26ea9d6a988d15bd0070611590f3652fdfa32bc9c153b3b5ed75ef4a88ee22c6953070e1bff4cefc0627a2973acba173f7d06a38b30789859f3a5f58f3ebe6ef596afd4bdf49c3b69e0290954f1be6d448c895113f4c20183abc78beabba7866133594aa7224e9624f6b8d124acf797b21b3ff3fbca23c1a6ee922f8189147b2e02a83f043eed4d8986ca815cfadadbdcc4c422712f4f650a8923d86d6fc0a6a34de8824c271c46b8b312bbeb616c53ee71594262b81e0079c059652517767b443e3e6f0b3196cef98cbb4f21dde9008e1fb5a8ba32f3ad2e5a4e35238abac1dfd26aa3396e0fb73ed'
D6_C_P_HEX = '7ca8823865624b28ec28c2885b5ab0706b61f1a9d840727ad7466b8ff387af8df1672e981307b9929c011f80b6dafe096b7710c33019d7c2f2a01f01a7be7b32942ab3b88a12d01c618694b641ada7d5119643b8ce347055b09213a133725176a0aa1bf3e0d76e6ebf6d418cce05115363e03014fe791ec1ad4db56ad8e673c7d17cf55c96623b177aa2abb198b47f9c3cb6e59dc816e8ff10e71e19c738330d093a42e3fa7fe1c9345eb36d35930a9c4cce8023aa406dbf71fd5f63d2ef0f0ca6dab79d8706c67721c0c185fbf89636c03fbcc711d916cb80448577f53e26898ae083dbe58ffef58f71a61f9ddaf8daa86ebc12b42b2e60c14da5e53cc3b7de6ed589807ca786f34dd38836479227b2cde67c5a393de6064a276e23558ab68ed89f17f285c7adcd9386a48b371194c468f624512c9bc41565f2d3a6ea8ec32ccaf15468fd027dbab8b5154283d2bef0dfa9d10f849b1b5556b04739259c3fa6958003777652e9cbce42c16e2286352242c81e970e91592e4126b2da1acd539305d56e5716fbc1305a42bc0a3e94187b714bf23f4f9844655b19adbb57863d33084ee9eec0c01a733bb7afa085263888d2d365177a9356fb3555fb62e1b1ea55543d6e76da22ffaf79a027cbbe466d9ee1e5a8deeb5d897425383ac756ee9617032e6ee0046b72efddd6e3c47e86dd811a14d84164d1fadb717990a31e37d5182a901abb0160d7202abf40285d4b8ad955fd66d42b74c7fdb4e12a7bb2b8d8b5924b66c17070c0944cd9707a28fdbd085d97fcbd150753e865c59b0084a1a5f7bc47cfcd608c63c86d747175a75b817149c80e7134659fa4b3579545f9b94b20868ec776b932a10bc9773960754bb4e2f1db617631e6a79dd41c2136308c6a388adf57d53fc360ba60c326aaac5b43842acf5a59067765fc30b570761d499969b47a17d19cedd91ec13f6311d435df8639cef63022453d9f83c3e5571ce18b58a1a1fa8028384fed294a51ed397507dc137f37d5e2f409534a29997d4ac3c3c76dc965ffaf776fff633643107debe47dd687cb03b22dcf8aeda85bbf3eaa4d35347da91b70aef42f840a119c897b9d0e72f6d9a75e2ef0485ab30eea3249296873abf019ff3098497231cd7c6af8151242ea853a965168591c350840d47f9647c0487c5f630c6961b626a05f1e9ad7bce6b41bf56a01d42d4c92af80506b700539c6a735e596672a1552b1dc64add7eb92da51e3b4b60cd28e76901b2e2447339aea549dc5bfea5df656f057d8170726f2c652249da5cb0ff517bd2317be9d3285e6379e99aef8b791e15df1c4739910484a0738b96cfc4ec9ac79e995bc09066642200bc7e33b73406ff1e9e07302477ad8dcf4f5ce996d45331f15f92d4cbb450422035e62797241b2c278cb0ab3833fcb3f3be4ed9b28a72b361b642268bcf5553902c9471d5e5757f3cee383b816fd77974211f09f20a354d0915d8b0460577ac3ffec436ae87e47bf765a0dd064677500a6efc3df8e536dd2f0c47a5783b792beb35803e6690d8ffba3beaae101c51313a34d5b4b530ef0e3e2f6c28096f2123fa9e994c1ef81f201fb1f27942b7f4b9a3546e77390a1833194b9ac3f351e3f36618a47bf2748310ca0c3d710241e1f56154fdaff6d6199d687c17c1febc6e9ee91d7a606c6fe905ffb8977faff4c58a865313e0a287cfb1a6f7baf6acf5f68a1c3d293d5866d73f18e52c525129aab567d6bf005f8ae255a49e1d69ea4ed095d43329310ee6dc59c5a4db4f4529b3298e8c1abc38b98fcf2cbb176370a7c69c4622283760dcd4e43fd334faf167afa6a38e40658636c1ce35ecee2d0903bf427133978ebbd8f60488da5444a00c7033ff785e2dde990dbdab1e5a9de24794d66c01643acaee601ac58e770adddc88daeb6cb7c08df4bc89030eb07b3d6f26776095f0d872d9288dc4b60548f8b2b6206dae809c6efc2c87b3461675f36a860c914905e71581dc8d7fd24f15525d2d4b7dd36ed0877b796672a55b7ecb1db86f438b7d0fd9768bdb6f8d30e1639f26e4cbd0900407569ecd06bc065123bdb018216c34934b7df0fdb51a22a782755e2999606e995513be8e84fba6ec8fcb703327749b2d3abc57a6c803af25ac855011c978c272a2d3ccf161588bab681d68620cfcdbb3eaa5898d6b2e6d0f7b6df5e2edc07e51ca695b1ae5b776ac663d09f8f126602f64340013c492e34f3e6ad50c44de2d04f57e507969433fab5b7f6d849dbf1b5460d8fc12e0231ac552431ba0b8c54a9436815012f49804be7048529975a812dee30916e9d0cc9653146f0e71ce47b3949292ccac8106fbeb9a15e3bd198e4db527f08412841c46fd423c047be29ee296cba0cc0a18b34e939efc7a950ad004d8309178eb85e33525df449ef988f4e85cb8bdf7b0531fe583a9c5bdf6bab03ef3821394a623953732fcd167ffa2f65b76d8198a273f8f811ebe35dc87103066a64c5c0df103db370a681d8707edda2c6b79287a283ff3c3dfe8469be08fa800ae3ec3cc7be744727782d98f5c2ea41b69d4772e82d80d32892bf00b0a5fea1a55043bf5907a14bf2c17e0bb231755eb717ae92791699efba83231f0257ae16bcbe748449fda35127ac8c0782e7d419ddca3c1bdd09afc023cd75117c90d35d78ca223f36801489fc2d91efb21c97c1c17098cec694ed9f61d09a98250f98f1d27cad3f0c77a634d5777d7c67bb59c3c27b76be1e13db70b6fa69972f303fb3320f6a838b1fbb95a04322a7524bf37091af054cd17dfb6b35784c0e2567d6a1cc29eda112ca7481a1d7b32f92b07c2b16e976ec98ab894d29aa56d9578bbbd899ce271d9c4367ada3e23cdcd8641599c6dec9771a8d0d1d2b230213df2e4d5252196e41af0f92fcbe06e2e08a8604543e12d6aa53136b2b0967901d425df3f79e37971b8eb41b840a9b166d711e4fe20497390b4832bf5c091628974c5509b625b5a62549020e21cf3f67c8576c0eb896eb24ebfcff391c40754198ca6c34bc1a7f6e376cd8b073f7f90567390c95dc85cdf939eafd25812238b077c5ed2c0166313138270204cec6979d626d195fdcbb7c772e92d0d73900ec578d5e5bcc1c5fe240210cfd6f9f3aaeb0b45692a943101b33f0d11f39125187b3e03c9341104f7e862f3b452e81ede4cf38d50827c3b2d38056bbb25c5772bb9402ce3eb0b32a78162746df6f272a902771e2d82011b219de15ec8a1ba8f3924ecdd6fa9c0bb190b4efa9db1fe1a2b204633e9217ae862adb0cfd65a7b3e0c6b455abf8b44f3205d5d8b4c88a73d5e3e9d6348f2647fba3cb10ebe5d33f9831de7cb2c41b43b95b54b5183b0e214c6cbe7a95a182c08d0c1ecdd0f27189d1b318ac6cded7d448ee3f1380c32d5ceb91ab784362505c8d12281de19b4f737b447d1555daabd6450a228eeb077bfc77cc61e2ee1902d6e9b737d0e54d697ff904b45bb1aa241592598a36467b34098d181492ca6a1bf3d3f4f01c2e1ccbc7d5949a71455709f547135b2aea0b3ecddc69e8139aaea159d2fe5a0b2b317f5341093fb8c252cc15b0a4ca045cbef1d11ac25fea996a220f04893a48b781218e64373efb3a597fbfd351ba6edf2c3997ebd6e9d8619b10e959df8cf5d45fb0a4eaf54ce6a24a82f0e44bd11521cc401655c8301223b8e6fed1f7204ec43e076347047506601940673c53a8c8279ffecd58cea9fa74861a0586be62dd1030698212050c3935d21115e22c49dc51209698c9880dea35eeeab6fcfe4c867e6adbdcf3de7a156ee1ed2c97703d9a790c43063c8a7816aa9d9d72593372db044ebf59e83037fbb7d704695192a6e4b0f2d4bfec02b4ff2fcba62bcd58d50aa13c40f5050b439ddf51c507e1c58beb40d11ad87aadfb84987907c6cddbd2f2465c21291c843a7c9d57c5bff6d1fcb67bbad29695b07c9a0905beb9dc3dd700f7453200f8c8ec'
D6_C_Q_HEX = 'f82407cc67750353ed5b47176be3dbb959fb6cc3695fe7192d6b3ca5562ffe3f4824f247ba29044d2e9fc7b2a77b177a6fd65c539b55c20850d97ef686f0ca47360e364e970fd205fc3c7476500486741b9585893443b675757caa844c0f0b461d9fa990ab4b7880f4b90c6b848ce017d77a1e867b4af773ac3756dee591e4abf88439302100758966cd77300c15a1e4e8c8eeaf4f75621b7fe777926fa3f8257d2cf974263a2eddce54aa7d8891e7bdc0d179560cff2a8c41897fe34b4529cef7e855773ff512f685b2b3ee6734bce70277e297d794b65cdb419666ac1d94f1ee088500263900787b2a94c0ac785bcc2d015516085ddfc39f4896b99f7c7949b1affb7f1476caf31c1d180f1aa2bd97f20a0ce52d3fa7bb5129de01a94ab305ab931c8be077bcb25a5f08acb331d66a00abbcfe5a13e2a61e87b8cbff7712944b6f685aa948bb42788d4ced3e4ce9c26363db8d2fd10f387abf5a9f58609134885b1dd2544f8d7b88168bdd456d2a93e4f95b1c1c06cf3adfbf733619e465cd246413b82eb0221592a9f8dfdecec3281eb950c98f2e269831350460d40e0a0db9e7fdd37a084fa89543f18992e8b69521c9a4fdd07ebf014f2ac0d69cd5755def704c6a59ada10c35ab0eb1e663e2d8b0e00e66f4baab53bffe5493dab21208f4439af9d4d0e09ad9ecd6bc0f162f2607caa04d518cd5d6d8ea1bcfd6b93ffd03caf72e8db7a8f55fc4ba55981f6caafd6812c2ac7bde3036d2a8c6318d783e6b3ea6575215b4439e11b5b2030b355b26a74e0edc27be426fd4e9db4fa83118eae8641370721e6269475b5dd39d6bbcf1dfce50a3a13fdc60ca758e0d8bb7d98bb04bc23961aadf04d18d817a8017fa0dcec060154f37ac4ef88c1af4c6ee6d7a5d982a3471642db6a4df4dbf16d67ec03ef0725c8e9928fda2979fa3e6b39cca43ab0cd967d4eb44f1741f45170a81c647f7f136a7aa09e7371637141cfc5aaeb0796f25c0e015b5e4c0a64a5b60bfbf57a401ad6424dc41b934233e9b38a1c09d23813651deb954a58b9a394362145b8531c6ed0fdd2f6f7abce317032c97c480f1bbf90d38516c4aba690cb936c6740076773a5e077d752754ce1f8f077637bc41b01626ec39250a197683fb4a191e7728d872e1b2dd72f6b34cf61feb11b7eedfe3ea47996611fe43f0db8e48c66cacfdd563596b7655f2ac181afc3db9587a84b5a222caf822d11e5ecc705087dcd19db0ca2442d76756f539cb681b680851a5b242f0b3f9cf1b6551411073d7c7435d558cbffa4e18fae95671b035b57cf3a78d111abf60d02d9f4ab366f6068c4454ef621046a34eab64e5f873fcf5108d92e5a2322accdffa088689496b143e10bc386ea31674d69808f23ec2fa618fafa8e992fdd360eb456f5a013f2ba2b43bb99bdda39423285ffaf6c236a5af0a2a6ccf8f031985b0b757c1712176de79737474dc296f31505a70fe81bc6da4a064eb1d95c109ac90dd1ee16cf963ccac3b8a9890d8a0fe1cd925041118acf3cef932653190b95e24d486ff5da35dd45f80beba164f998484ed3e9dd3fd86d1235cd6f5df31484a35a615d0d4d9b88bc5795b742c031fc79a0659c07871b00299a9965fdc1fa014c2ec871ed2e512bd9ec834af1c3f1e8563a7f17fd7fa5369e55bc437c7909457b3ecd8c4624f66bc5a26280663b40159573100de89f25268ccc5d3447de78110f9db493d676dac621cb8e238b1c17e3dbf1719abc8122d640b09a553806aed94bc04b60d097ae17c83e1e4cdea32db9bddc3f9a293ffdf29541da441f59faf913ad52a131b0e2379ec815c05acf22ed0a60a8d1b63ec617eac10a8c990f16197160a3d029d12038c4946bf0e9fa88a35a32f6618e45d9d3324e51ffe4b568973ec2f1e2320044570bea5ab94819f36421fa7a04d4636de106a434604e75c0999fa9d0f3b12ec2b7144f8dab557fb0117a39e9f4c4bbdb53439805f42c76455f16a89762dd91629cf447c99b3403573e7846a1c0781bf0b7382f62fa76dc4ecc88f1ecf3b79688a665c5316f28afa2a43206e93cb01aef15974beb7b974b8f7b3715bfdfc6261606dded9ee2705737c431c6433c3a4512ab9be4b5c909a842850b1c5caa1cd0693e39cbf505797f030772509472ef91ed699'
T17_B_SPEC = [((((((0, 15), 9), (6, 13)), ((3, 11), (4, 14))), (((16, 7), (2, 8)), ((1, 10), (5, 12)))), 2295), (((((16, 4), (0, 10)), ((3, 9), (6, 12))), ((((1, 14), 8), (7, 13)), ((2, 11), (5, 15)))), 573), (((((16, 4), (2, 10)), ((1, 9), (7, 13))), ((((3, 14), 11), (5, 12)), ((0, 8), (6, 15)))), 5814), (((((16, 7), (2, 11)), ((1, 9), (5, 12))), ((((0, 14), 10), (4, 13)), ((3, 8), (6, 15)))), 1174), ((((((2, 14), 9), (6, 12)), ((0, 10), (4, 15))), (((16, 5), (1, 11)), ((3, 8), (7, 13)))), 6550), (((((16, 7), (2, 9)), ((0, 11), (5, 13))), ((((1, 14), 10), (6, 12)), ((3, 8), (4, 15)))), 13133), ((((((1, 15), 11), (6, 13)), ((2, 9), (4, 14))), (((16, 5), (3, 8)), ((0, 10), (7, 12)))), 9412), ((((((1, 14), 8), (7, 12)), ((2, 11), (4, 15))), (((16, 5), (0, 10)), ((3, 9), (6, 13)))), 11665), (((((16, 7), (3, 11)), ((1, 9), (4, 13))), ((((0, 14), 8), (6, 12)), ((2, 10), (5, 15)))), 17468), (((((16, 4), (2, 10)), ((1, 8), (7, 13))), ((((3, 14), 11), (5, 12)), ((0, 9), (6, 15)))), 1110), ((((((2, 15), 9), (7, 13)), ((1, 10), (5, 14))), (((16, 4), (0, 11)), ((3, 8), (6, 12)))), 7700), (((((16, 0), (8, 4)), ((12, 2), (10, 6))), (((14, 1), (9, 5)), ((13, 3), (11, (7, 15))))), 27302), (((((4, 12), (0, 16)), ((8, 6), (14, 2))), (((10, 5), (13, 1)), ((9, 7), (15, (3, 11))))), 7235), (((((6, 14), (2, 10)), ((4, 12), (0, 16))), (((8, 7), (15, 3)), ((11, 5), (13, (1, 9))))), 6019), (((((2, 10), (6, 14)), ((16, 0), (8, 4))), (((12, 3), (11, 7)), ((15, 1), (9, (5, 13))))), 15157), (((((12, 4), (9, 0)), ((15, 7), (5, 11))), (((16, 3), (1, 14)), ((10, 6), (8, (13, 2))))), 2431), (((((5, 12), (2, 16)), ((4, 9), (0, 13))), (((14, 3), (8, 7)), ((15, 6), (11, (1, 10))))), 4225)]
T17_B_HOLE = ((((1, 10), (6, 12)), ((3, 9), (5, 15))), (((2, 8), (4, 14)), ((0, 11), (7, 13))))
T17_C_SPEC = [((((((0, 15), 9), (6, 13)), ((3, 11), (4, 14))), (((16, 7), (2, 8)), ((1, 10), (5, 12)))), 2615), (((((16, 4), (0, 10)), ((3, 9), (6, 12))), ((((1, 14), 8), (7, 13)), ((2, 11), (5, 15)))), 1016), (((((16, 4), (2, 10)), ((1, 9), (7, 13))), ((((3, 14), 11), (5, 12)), ((0, 8), (6, 15)))), 4570), (((((16, 7), (2, 11)), ((1, 9), (5, 12))), ((((0, 14), 10), (4, 13)), ((3, 8), (6, 15)))), 868), ((((((2, 14), 9), (6, 12)), ((0, 10), (4, 15))), (((16, 5), (1, 11)), ((3, 8), (7, 13)))), 6119), (((((16, 7), (2, 9)), ((0, 11), (5, 13))), ((((1, 14), 10), (6, 12)), ((3, 8), (4, 15)))), 14206), ((((((1, 15), 11), (6, 13)), ((2, 9), (4, 14))), (((16, 5), (3, 8)), ((0, 10), (7, 12)))), 8957), ((((((1, 14), 8), (7, 12)), ((2, 11), (4, 15))), (((16, 5), (0, 10)), ((3, 9), (6, 13)))), 11333), (((((16, 5), (1, 10)), ((3, 8), (7, 13))), ((((0, 14), 9), (4, 12)), ((2, 11), (6, 15)))), 374), (((((16, 7), (3, 11)), ((1, 9), (4, 13))), ((((0, 14), 8), (6, 12)), ((2, 10), (5, 15)))), 17579), (((((16, 4), (2, 10)), ((1, 8), (7, 13))), ((((3, 14), 11), (5, 12)), ((0, 9), (6, 15)))), 1510), ((((((2, 15), 9), (7, 13)), ((1, 10), (5, 14))), (((16, 4), (0, 11)), ((3, 8), (6, 12)))), 7452), (((((16, 0), (8, 4)), ((12, 2), (10, 6))), (((14, 1), (9, 5)), ((13, 3), (11, (7, 15))))), 27531), (((((4, 12), (0, 16)), ((8, 6), (14, 2))), (((10, 5), (13, 1)), ((9, 7), (15, (3, 11))))), 7292), (((((6, 14), (2, 10)), ((4, 12), (0, 16))), (((8, 7), (15, 3)), ((11, 5), (13, (1, 9))))), 6185), (((((2, 10), (6, 14)), ((16, 0), (8, 4))), (((12, 3), (11, 7)), ((15, 1), (9, (5, 13))))), 15008), (((((12, 4), (9, 0)), ((15, 7), (5, 11))), (((16, 3), (1, 14)), ((10, 6), (8, (13, 2))))), 2215), (((((5, 12), (2, 16)), ((4, 9), (0, 13))), (((14, 3), (8, 7)), ((15, 6), (11, (1, 10))))), 4433)]
T17_C_HOLE = ((((1, 10), (6, 12)), ((3, 9), (5, 15))), (((2, 8), (4, 14)), ((0, 11), (7, 13))))

# Paley Type-I Hadamard matrix H_68 (p = 67 == 3 mod 4; pure integer quadratic residues mod 67)
_QR67 = frozenset(pow(x, 2, 67) for x in range(1, 67))
_H68 = tuple(
    tuple(
        1 if (i == 0 or j == 0) else (1 if ((i - j) % 67 != 0 and (i - j) % 67 in _QR67) else -1)
        for j in range(68)
    )
    for i in range(68)
)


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


def _sc_mul(a, b):
    """Exact multiplication of scaled integers (m, e) representing m * 2^e."""
    ma, ea = a; mb, eb = b
    if ma == 0 or mb == 0:
        return (0, 0)
    return (ma * mb, ea + eb)


def _sc_add(a, b):
    """Exact addition of scaled integers (m, e) representing m * 2^e."""
    ma, ea = a; mb, eb = b
    if mb == 0:
        return a
    if ma == 0:
        return b
    if ea == eb:
        return (ma + mb, ea)
    if ea > eb:
        return ((ma << (ea - eb)) + mb, eb)
    return (ma + (mb << (eb - ea)), ea)


def _sc_to_int(a):
    ma, ea = a
    return 0 if ma == 0 else (ma << ea)


def _mk_bal(arr):
    if len(arr) == 1:
        return arr[0]
    m = len(arr) >> 1
    return (_mk_bal(arr[:m]), _mk_bal(arr[m:]))


_T17_TOP = _mk_bal(list(range(17)))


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


def _paley68_sylvester_row_vec(row, nr, n_cols):
    """Row vector of zero-sum orthogonal Paley-Sylvester submatrix H_68 x H_{nr//68} (last col flipped so M[nr-1][n_cols-1]==+1)."""
    r68 = row % 68
    rp = row // 68
    hrow = _H68[r68]
    out = [0] * n_cols
    for col_idx in range(n_cols):
        c = col_idx + 1
        s = hrow[c % 68]
        if (rp & (c // 68)).bit_count() & 1:
            s = -s
        out[col_idx] = s
    c = n_cols
    lr68 = (nr - 1) % 68
    lrp = (nr - 1) // 68
    ls = _H68[lr68][c % 68]
    if (lrp & (c // 68)).bit_count() & 1:
        ls = -ls
    if ls == -1:
        out[n_cols - 1] = -out[n_cols - 1]
    return out


def build_witness_trees():
    """Deterministically materialize full 2,367,487-leaf rooted binary trees L and R into array('i')."""
    PB, QB = _unpack_kgroup(32, 64, 11, 6, D5_B_P_HEX, D5_B_Q_HEX)
    PC, QC = _unpack_kgroup(64, 32, 11, 6, D6_C_P_HEX, D6_C_Q_HEX)

    def build_L():
        left = array.array("i"); right = array.array("i"); leaf = array.array("i")
        top_list = []
        for t_tup, cnt in T17_C_SPEC:
            top_list.extend([t_tup] * cnt)
        t_pos = [0]
        def add_small(t_tup, lmap):
            if isinstance(t_tup, int):
                nid = len(left); left.append(-1); right.append(-1); leaf.append(lmap[t_tup]); return nid
            lc = add_small(t_tup[0], lmap); rc = add_small(t_tup[1], lmap)
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        def build_row_graft(r):
            is_hole = (r == R_DIM - 1)
            items = list(range(C_DIM - (1 if is_hole else 0)))
            def rec(sub, depth, path):
                if depth < 6:
                    row_d = path * R_DIM + r; nr_d = R_DIM << depth; m_d = 11 << (6 - depth)
                    sh = depth + 1; off = 768 >> sh
                    svec = _paley68_sylvester_row_vec(row_d, nr_d, m_d)
                    A, B = [], []
                    for i in sub:
                        if i < 768:
                            if ((i >> sh) & 1) == 0: A.append(i)
                            else: B.append(i)
                        else:
                            s = svec[(i >> sh) - off]; bit = (i >> depth) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                elif depth == 6:
                    rp = (r >> 1) & 31; qs = 1 if (r & 1) == 0 else -1
                    Pg = PC[path][rp]; Qg = QC[path][rp]
                    A, B = [], []
                    for i in sub:
                        blk = i >> 7
                        if blk < 6:
                            s = qs * Qg[blk]; bit = i & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                        else:
                            s = Pg[blk - 6]; bit = (i >> 6) & 1
                            if (bit == 1) if s == 1 else (bit == 0): B.append(i)
                            else: A.append(i)
                else:
                    lmap = {(i >> 7): r * C_DIM + i for i in sub}
                    if is_hole and path == 127:
                        assert len(lmap) == 16 and 16 not in lmap
                        return add_small(T17_C_HOLE, lmap)
                    assert len(lmap) == 17
                    tt = top_list[t_pos[0]]; t_pos[0] += 1
                    return add_small(tt, lmap)
                lc = rec(A, depth + 1, path << 1); rc = rec(B, depth + 1, (path << 1) | 1)
                nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
            return rec(items, 0, 0)
        grs = [build_row_graft(r) for r in range(R_DIM)]
        assert t_pos[0] == 139263
        def jbal(arr):
            if len(arr) == 1: return arr[0]
            m = len(arr) >> 1; lc = jbal(arr[:m]); rc = jbal(arr[m:])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        blks = [jbal(grs[64 * b : 64 * (b + 1)]) for b in range(17)]
        def jtop(t):
            if isinstance(t, int): return blks[t]
            lc = jtop(t[0]); rc = jtop(t[1])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        return jtop(_T17_TOP), left, right, leaf

    def build_R():
        left = array.array("i"); right = array.array("i"); leaf = array.array("i")
        top_list = []
        for t_tup, cnt in T17_B_SPEC:
            top_list.extend([t_tup] * cnt)
        t_pos = [0]
        def add_small(t_tup, lmap):
            if isinstance(t_tup, int):
                nid = len(left); left.append(-1); right.append(-1); leaf.append(lmap[t_tup]); return nid
            lc = add_small(t_tup[0], lmap); rc = add_small(t_tup[1], lmap)
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        def build_col_graft(c):
            is_hole = (c == C_DIM - 1)
            items = list(range(R_DIM - (1 if is_hole else 0)))
            def rec(sub, depth, path):
                if depth < 5:
                    row_d = path * C_DIM + c; nr_d = C_DIM << depth; m_d = 11 << (5 - depth)
                    sh = depth + 1; off = 384 >> sh
                    svec = _paley68_sylvester_row_vec(row_d, nr_d, m_d)
                    A, B = [], []
                    for i in sub:
                        if i < 384:
                            if ((i >> sh) & 1) == 0: A.append(i)
                            else: B.append(i)
                        else:
                            s = svec[(i >> sh) - off]; bit = (i >> depth) & 1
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
                else:
                    lmap = {(i >> 6): i * C_DIM + c for i in sub}
                    if is_hole and path == 63:
                        assert len(lmap) == 16 and 16 not in lmap
                        return add_small(T17_B_HOLE, lmap)
                    assert len(lmap) == 17
                    tt = top_list[t_pos[0]]; t_pos[0] += 1
                    return add_small(tt, lmap)
                lc = rec(A, depth + 1, path << 1); rc = rec(B, depth + 1, (path << 1) | 1)
                nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
            return rec(items, 0, 0)
        grs = [build_col_graft(c) for c in range(C_DIM)]
        assert t_pos[0] == 139263
        def jbal(arr):
            if len(arr) == 1: return arr[0]
            m = len(arr) >> 1; lc = jbal(arr[:m]); rc = jbal(arr[m:])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        blks = [jbal(grs[128 * b : 128 * (b + 1)]) for b in range(17)]
        def jtop(t):
            if isinstance(t, int): return blks[t]
            lc = jtop(t[0]); rc = jtop(t[1])
            nid = len(left); left.append(lc); right.append(rc); leaf.append(-1); return nid
        return jtop(_T17_TOP), left, right, leaf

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
    """Flat integer-stack streaming SHA-256 of canonical Newick string (zero tuple allocations)."""
    h = hashlib.sha256(); nbytes = 0
    buf = []; st = [root]
    while st:
        x = st.pop()
        if x == -1: buf.append(",")
        elif x == -2: buf.append(")")
        else:
            lf = leaf[x]
            if lf != -1: buf.append(str(lf))
            else: buf.append("("); st.append(-2); st.append(right[x]); st.append(-1); st.append(left[x])
        if len(buf) >= 8192:
            chunk = "".join(buf).encode(); h.update(chunk); nbytes += len(chunk); buf.clear()
    buf.append(";"); chunk = "".join(buf).encode(); h.update(chunk); nbytes += len(chunk)
    return h.hexdigest(), nbytes


def hash_perm(pi):
    h = hashlib.sha256()
    buf = []
    for i, x in enumerate(pi):
        buf.append(str(x) if i == 0 else "," + str(x))
        if len(buf) >= 8192:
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
    offs = array.array("i", [0]); cols = array.array("h"); vals = array.array("i")
    for ks, vs in rows:
        cols.extend(ks); vals.extend(vs); offs.append(len(cols))
    return offs, cols, vals


def _row_dict(sp, q):
    offs, cols, vals = sp
    return {cols[i]: vals[i] for i in range(offs[q], offs[q + 1])}


def build_sparse_dual_csr(top, fr_top, lT, rT, top_dim, frG, gr, lG, rG, lfG, map_G):
    """Build CSR sparse graft-row matrix (offs, cols[int16], vals[int32]) verified by TWO independent methods:
    (1) Top-down tree descent: DFS-preorder contiguous interval partitioning for <=17-leaf subtrees
        (proven identical to bitmask membership on every top split via exact interval-bitmask assertions)
        + child-partitioned top-down bitmask determinant for >17-leaf subtrees;
    (2) Independent zero-descent method: precomputed pairwise top-LCA tallying for <=17-leaf subtrees,
        precomputed ancestor-chain integer count-DP for 17 < |cq|+|dq| <= anc_cut, and branchless
        kT-node bottom-up postorder integer count-DP for |cq|+|dq| > anc_cut.
    Every single row is cross-checked for bit-for-bit equality between Method 1 and Method 2!
    """
    kT = len(top)
    node_to_ti = {u: i for i, u in enumerate(top)}
    fr_to_cid = {f: cid for cid, f in enumerate(fr_top)}
    t_lc = [-1] * kT; t_rc = [-1] * kT
    t_lmask = [0] * kT; t_rmask = [0] * kT; t_umask = [0] * kT
    t_lo = [0] * kT; t_mid = [0] * kT; t_hi = [0] * kT
    t_l_lvs = [None] * kT; t_r_lvs = [None] * kT
    for i in range(kT - 1, -1, -1):
        u = top[i]; lc = lT[u]; rc = rT[u]
        if lc in node_to_ti:
            li = node_to_ti[lc]; t_lc[i] = li; lm = t_umask[li]; llv = t_l_lvs[li] + t_r_lvs[li]
            lo_i = t_lo[li]; mid_i = t_hi[li]
        else:
            cid = fr_to_cid[lc]; t_lc[i] = -(cid + 1); lm = 1 << cid; llv = [cid]
            lo_i = cid; mid_i = cid
        if rc in node_to_ti:
            ri = node_to_ti[rc]; t_rc[i] = ri; rm = t_umask[ri]; rlv = t_l_lvs[ri] + t_r_lvs[ri]
            assert t_lo[ri] == mid_i + 1
            hi_i = t_hi[ri]
        else:
            cid = fr_to_cid[rc]; t_rc[i] = -(cid + 1); rm = 1 << cid; rlv = [cid]
            assert cid == mid_i + 1
            hi_i = cid
        assert lm == ((1 << (mid_i + 1)) - 1) ^ ((1 << lo_i) - 1)
        assert rm == ((1 << (hi_i + 1)) - 1) ^ ((1 << (mid_i + 1)) - 1)
        t_lmask[i] = lm; t_rmask[i] = rm; t_umask[i] = lm | rm
        t_lo[i] = lo_i; t_mid[i] = mid_i; t_hi[i] = hi_i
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
    cols = array.array("h")
    vals = array.array("i")
    cLL = [0] * kT; cLR = [0] * kT; cRL = [0] * kT; cRR = [0] * kT
    cntL_n = [0] * (kT + top_dim); cntR_n = [0] * (kT + top_dim); z_top = [0] * top_dim
    acc = [0] * kT; stamp = [0] * kT; cur_stamp = 0; touched = []
    nz_total = 0; pair_total = 0; qi = 0
    anc_cut = 128 if top_dim >= 2000 else 64

    t_lm = t_lmask; tlc = t_lc; trc = t_rc; tmid = t_mid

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
                lvs[u] = (map_G[lf],)
            else:
                lu = lG[u]; ru = rG[u]
                ll = lvs.get(lu); rl = lvs.get(ru)
                if ll is not None and rl is not None and len(ll) + len(rl) <= 17:
                    if len(ll) == 1 and len(rl) == 1:
                        lvs[u] = (ll[0], rl[0]) if ll[0] < rl[0] else (rl[0], ll[0])
                    else:
                        lvs[u] = tuple(sorted(ll + rl))
                else:
                    if ll is not None:
                        m = 0
                        for c in ll: m |= (1 << c)
                        gm[lu] = m
                    if rl is not None:
                        m = 0
                        for c in rl: m |= (1 << c)
                        gm[ru] = m
                    gm[u] = gm[lu] | gm[ru]

        for q in sub_gr:
            assert gr[qi] == q; qi += 1
            lu = lG[q]; ru = rG[q]
            la = lvs.get(lu); lb = lvs.get(ru)
            if la is not None and lb is not None:
                nla = len(la); nlb = len(lb)
                pair_total += nla * nlb
                if nla == 1 and nlb == 1:
                    a = la[0]; b = lb[0]
                    # Method 1: Top-down interval descent
                    ti = 0
                    while True:
                        m = tmid[ti]
                        if a <= m:
                            if b <= m: ti = tlc[ti]
                            else: k1 = ti; v1 = 1; break
                        else:
                            if b > m: ti = trc[ti]
                            else: k1 = ti; v1 = -1; break
                    # Method 2: Precomputed pairwise LCA table
                    v2 = lca[a][b]
                    if v2 > 0: assert k1 == v2 - 1 and v1 == 1
                    else: assert v2 < 0 and k1 == -v2 - 1 and v1 == -1
                    cols.append(k1); vals.append(v1); nz_total += 1; offs.append(nz_total)
                    continue
                # Method 1: Zero-alloc top-down index-slice interval partition on sorted (la, lb) (|la|+|lb| <= 17)
                cur_stamp += 1; cs = cur_stamp; touched.clear()
                st = []; ti = 0; a0 = 0; a1 = nla; b0 = 0; b1 = nlb
                while True:
                    m = tmid[ti]
                    if la[a1 - 1] <= m and lb[b1 - 1] <= m:
                        ti = tlc[ti]
                        if ti >= 0: continue
                    elif la[a0] > m and lb[b0] > m:
                        ti = trc[ti]
                        if ti >= 0: continue
                    else:
                        am = a0
                        while am < a1 and la[am] <= m: am += 1
                        bm = b0
                        while bm < b1 and lb[bm] <= m: bm += 1
                        n_lc = am - a0; n_rc = a1 - am
                        n_ld = bm - b0; n_rd = b1 - bm
                        det = n_lc * n_rd - n_ld * n_rc
                        if det:
                            stamp[ti] = cs; acc[ti] = det; touched.append(ti)
                            cols.append(ti); vals.append(det); nz_total += 1
                        if n_lc and n_ld:
                            li = tlc[ti]
                            if li >= 0:
                                if n_rc and n_rd:
                                    ri = trc[ti]
                                    if ri >= 0: st.append((ri, am, a1, bm, b1))
                                if n_lc == 1 and n_ld == 1:
                                    ax = la[a0]; bx = lb[b0]; ti2 = li
                                    while True:
                                        m2 = tmid[ti2]
                                        if ax <= m2:
                                            if bx <= m2: ti2 = tlc[ti2]
                                            else:
                                                stamp[ti2] = cs; acc[ti2] = 1; touched.append(ti2)
                                                cols.append(ti2); vals.append(1); nz_total += 1; break
                                        else:
                                            if bx > m2: ti2 = trc[ti2]
                                            else:
                                                stamp[ti2] = cs; acc[ti2] = -1; touched.append(ti2)
                                                cols.append(ti2); vals.append(-1); nz_total += 1; break
                                else:
                                    ti = li; a1 = am; b1 = bm; continue
                        elif n_rc and n_rd:
                            ri = trc[ti]
                            if ri >= 0:
                                if n_rc == 1 and n_rd == 1:
                                    ax = la[am]; bx = lb[bm]; ti2 = ri
                                    while True:
                                        m2 = tmid[ti2]
                                        if ax <= m2:
                                            if bx <= m2: ti2 = tlc[ti2]
                                            else:
                                                stamp[ti2] = cs; acc[ti2] = 1; touched.append(ti2)
                                                cols.append(ti2); vals.append(1); nz_total += 1; break
                                        else:
                                            if bx > m2: ti2 = trc[ti2]
                                            else:
                                                stamp[ti2] = cs; acc[ti2] = -1; touched.append(ti2)
                                                cols.append(ti2); vals.append(-1); nz_total += 1; break
                                else:
                                    ti = ri; a0 = am; b0 = bm; continue
                    if not st: break
                    ti, a0, a1, b0, b1 = st.pop()
                # Method 2: Independent pairwise LCA tallying subtracting from acc; exact equality iff acc[idx]==0 for all touched!
                for a in la:
                    row = lca[a]
                    for b in lb:
                        v = row[b]
                        if v > 0:
                            idx = v - 1
                            if stamp[idx] != cs: stamp[idx] = cs; acc[idx] = -1; touched.append(idx)
                            else: acc[idx] -= 1
                        elif v < 0:
                            idx = -v - 1
                            if stamp[idx] != cs: stamp[idx] = cs; acc[idx] = 1; touched.append(idx)
                            else: acc[idx] += 1
                for idx in touched:
                    assert acc[idx] == 0
                offs.append(nz_total)
            else:
                cq = gm[lu]; dq = gm[ru]
                ncq = bc(cq); ndq = bc(dq)
                pair_total += ncq * ndq
                # Method 1: Child-partitioned top-down bitmask determinant
                d1 = {}; st = []
                ti = 0; uc = cq; ud = dq
                while True:
                    lm = t_lm[ti]; lc_m = lm & uc; ld_m = lm & ud
                    if lc_m == uc and ld_m == ud:
                        ti = tlc[ti]
                        if ti >= 0: continue
                    elif not (lc_m or ld_m):
                        ti = trc[ti]
                        if ti >= 0: continue
                    else:
                        rc_m = uc ^ lc_m; rd_m = ud ^ ld_m
                        det = bc(lc_m) * bc(rd_m) - bc(ld_m) * bc(rc_m)
                        if det: d1[ti] = det
                        if lc_m and ld_m:
                            li = tlc[ti]
                            if li >= 0:
                                if rc_m and rd_m:
                                    ri = trc[ti]
                                    if ri >= 0: st.append((ri, rc_m, rd_m))
                                ti = li; uc = lc_m; ud = ld_m; continue
                        if rc_m and rd_m:
                            ri = trc[ti]
                            if ri >= 0:
                                ti = ri; uc = rc_m; ud = rd_m; continue
                    if not st: break
                    ti, uc, ud = st.pop()
                # Method 2: Ancestor-chain DP or branchless postorder DP
                d2 = {}
                if ncq + ndq <= anc_cut:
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
                nz_total += len(d1); offs.append(nz_total)

    assert qi == len(gr)
    csize = [bc(t_umask[i]) for i in range(kT)]
    return (offs, cols, vals), t_lmask, t_rmask, t_umask, csize, nz_total, pair_total


def _gray_enum_bucket_weighted(sp, k_indices, q_full, q_bridges, act_pos):
    """Exact reflected Gray code with exact identical/negated row weight collapsing and density-sorted sparse incremental updates!"""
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

    # Sort columns by ascending pattern density so bit 0 (flipping 50% of Gray steps) touches the fewest patterns!
    col_nnz = [sum(1 for r in range(npat) if pats[r][bi] != 0) for bi in range(m)]
    perm = sorted(range(m), key=lambda bi: col_nnz[bi])
    k_ord = [k_indices[bi] for bi in perm]
    pats_ord = [tuple(p[bi] for bi in perm) for p in pats]
    br_ord = [[bv[bi] for bi in perm] for bv in br_vecs]

    sparse_fc = [tuple((r, 2 * pats_ord[r][bi], ws[r]) for r in range(npat) if pats_ord[r][bi] != 0) for bi in range(m)]
    sparse_bc = [tuple((j, 2 * br_ord[j][bi]) for j in range(nb) if br_ord[j][bi] != 0) for bi in range(m)]
    cur_f = [sum(pats_ord[r]) for r in range(npat)]
    cur_b = [sum(br_ord[j]) for j in range(nb)]
    s_abs = 0; z_cnt = 0
    for r in range(npat):
        v = cur_f[r]; w = ws[r]
        if v == 0: z_cnt += w
        elif v < 0: s_abs -= w * v
        else: s_abs += w * v

    bit_to_act = [1 << act_pos[u] if u in act_pos else 0 for u in k_ord]
    bit_to_orig = [1 << u for u in k_ord]

    buckets = {}; prev_g = 0; visited = 0; p_act = 0; orig_m = 0
    for step in range(n_states):
        g = step ^ (step >> 1)
        if step:
            bit = (g ^ prev_g).bit_length() - 1
            if (g >> bit) & 1:
                p_act |= bit_to_act[bit]; orig_m |= bit_to_orig[bit]
                for r, d2v, w in sparse_fc[bit]:
                    old = cur_f[r]; nv = old - d2v; cur_f[r] = nv
                    if old == 0: z_cnt -= w
                    elif old < 0: s_abs += w * old
                    else: s_abs -= w * old
                    if nv == 0: z_cnt += w
                    elif nv < 0: s_abs -= w * nv
                    else: s_abs += w * nv
                for j, d2v in sparse_bc[bit]:
                    cur_b[j] -= d2v
            else:
                p_act &= ~bit_to_act[bit]; orig_m &= ~bit_to_orig[bit]
                for r, d2v, w in sparse_fc[bit]:
                    old = cur_f[r]; nv = old + d2v; cur_f[r] = nv
                    if old == 0: z_cnt -= w
                    elif old < 0: s_abs += w * old
                    else: s_abs -= w * old
                    if nv == 0: z_cnt += w
                    elif nv < 0: s_abs -= w * nv
                    else: s_abs += w * nv
                for j, d2v in sparse_bc[bit]:
                    cur_b[j] += d2v
        prev_g = g; visited += 1
        key = (p_act, tuple(cur_b))
        ent = buckets.get(key)
        if ent is None or s_abs > ent[0]:
            buckets[key] = [s_abs, 1, (1, z_cnt), orig_m]
        elif s_abs == ent[0]:
            ent[1] += 1; ent[2] = _sc_add(ent[2], (1, z_cnt))

    assert visited == n_states
    chk_s = 0; chk_z = 0
    for r in range(npat):
        chk = sum((-pats_ord[r][bi] if ((prev_g >> bi) & 1) else pats_ord[r][bi]) for bi in range(m))
        assert chk == cur_f[r]
        if chk == 0: chk_z += ws[r]
        elif chk < 0: chk_s -= ws[r] * chk
        else: chk_s += ws[r] * chk
    assert chk_s == s_abs and chk_z == z_cnt
    for j in range(nb):
        chk = sum((-br_ord[j][bi] if ((prev_g >> bi) & 1) else br_ord[j][bi]) for bi in range(m))
        assert chk == cur_b[j]
    return buckets, npat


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
                pm = _sc_mul(muA, muB)
                out[key] = [tot, cA * cB, (pm[0], pm[1] + zv), rA | rB]
            elif tot == ent[0]:
                pm = _sc_mul(muA, muB)
                ent[1] += cA * cB; ent[2] = _sc_add(ent[2], (pm[0], pm[1] + zv))
    return out


def _exact_hadamard_cauchy_layer(sp, K_norm, Q_sw, Q_full, q_br, act_set, unique_bs):
    """Exact Constant-Sign Dominance + Pure-Integer Cauchy-Schwarz Closed-Form Certification (strict 4*Q_sw > m)."""
    offs, cols, vals = sp
    m = len(K_norm); qsw = len(Q_sw)
    rows = list(Q_full) + [q_br]; nr = len(rows)
    holes = [u for u in K_norm if u in act_set]
    assert len(holes) == 1
    u_hole = holes[0]
    rd_br = _row_dict(sp, q_br)
    assert rd_br.get(u_hole, 0) == 0
    K_ord = [u for u in K_norm if u != u_hole] + [u_hole]
    k_pos = {u: c for c, u in enumerate(K_ord)}
    q_pos = {u: j for j, u in enumerate(Q_sw)}

    qsw_sgn = [0] * qsw
    col_bits = [0] * m
    last_row = [0] * m
    for r, q in enumerate(rows):
        bit_r = 1 << r
        q_seen = 0; k_seen = 0
        is_last = (r == nr - 1)
        for idx in range(offs[q], offs[q + 1]):
            u = cols[idx]; v = vals[idx]
            qp = q_pos.get(u)
            if qp is not None:
                assert v == 4 or v == -4
                sv = 1 if v == 4 else -1
                if r == 0: qsw_sgn[qp] = sv
                else: assert sv == qsw_sgn[qp]
                q_seen += 1
            else:
                kp = k_pos.get(u)
                if kp is not None:
                    assert not (is_last and kp == m - 1)
                    assert v == 1 or v == -1
                    if v == -1: col_bits[kp] |= bit_r
                    if is_last: last_row[kp] = v
                    k_seen += 1
        assert q_seen == qsw and k_seen == (m - 1 if is_last else m)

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
    for j, u in enumerate(Q_sw):
        if qsw_sgn[j] == -1: z_plus_mask |= (1 << u)
        else: z_minus_mask |= (1 << u)

    def rep_x(k_neg, sh):
        mk = (1 << u_hole) if sh else 0
        for c in range(m - 1):
            xc = -last_row[c] if c < k_neg else last_row[c]
            if xc == -1: mk |= (1 << K_ord[c])
        return mk

    combs = [_comb(m - 1, k) for k in range(m)]
    m1 = m - 1; q4 = 4 * qsw; base_nr = (nr - 1) * q4
    res = {}
    for b in unique_bs:
        for sh in (0, 1):
            h = h_coef if sh == 0 else -h_coef
            best = -1; tcnt = 0; tmult = (0, 0); best_k = 0; best_zm = 0
            for sZ, zm in ((1, z_plus_mask), (-1, z_minus_mask)):
                c0 = base_nr - sZ * h
                b0 = b + q4 * sZ
                for k in range(m):
                    sL = m1 - (k << 1)
                    br = b0 + sL
                    val = c0 - sZ * sL + (br if br >= 0 else -br)
                    if val > best:
                        best = val; best_k = k; best_zm = zm
                        ck = combs[k]; tcnt = ck; tmult = (ck, 1 if br == 0 else 0)
                    elif val == best:
                        ck = combs[k]; tcnt += ck; tmult = _sc_add(tmult, (ck, 1 if br == 0 else 0))
            res[(b, sh)] = (best, tcnt, tmult, rep_x(best_k, sh) | best_zm)
    return res, u_hole, {
        "rows": nr, "m_norm": m, "q_sw": qsw, "z_max_case2": z_max,
        "cs_l1_ub": cs_ub, "strict_margin": margin, "branch_steps": len(unique_bs) * 2 * 2 * m,
    }


def _exact_kgroup_paired(sp, Z_norm, C_groups, Q_groups, q_br, act_set, unique_bs, t_thresh):
    """Exact k-group separable +-paired certification using exact bitmask max(p, q) identities!
    Supports BOTH same-parity (even-even / odd-odd) AND mixed-parity (m_z odd, m_a even, e.g. 11 & 6):
      - Same parity (p = m_z & 1 == m_a & 1, n_lev = (m_a - p)/2):
          sum_r max(|p_r|, |q_r|) = sum_r (p + max(0, |p_r| - m_a)) + 2 * sum_k bc(mp[k] | mq[k])
      - Mixed parity (m_z odd, m_a even, n_lev = m_a/2):
          mp[k] = [|p_r| >= 2k+3], mq[k] = [|q_r| >= 2k+2];
          sum_r max(|p_r|, |q_r|) = sum_r (1 + max(0, |p_r| - m_a))
                                    + sum_{k=0}^{n_lev-1} bc(mp[k] | mq[k])
                                    + sum_{k=0}^{n_lev-2} bc(mp[k] | mq[k+1]),
          and |p_r| != |q_r| ALWAYS -> zc == 0 identically on every full pair!
    Stores abs vectors as compact bytes (38x less RAM than list[int]).
    """
    offs, cols, vals = sp
    ng = len(C_groups); m_z = len(Z_norm); m_a = len(C_groups[0])
    pz = m_z & 1; pa = m_a & 1
    mixed = (pz != pa)
    if mixed:
        assert pz == 1 and pa == 0
        n_lev = m_a >> 1
    else:
        n_lev = (m_a - pz) >> 1
    holes = [u for u in Z_norm if u in act_set]
    assert len(holes) == 1
    u_hole = holes[0]
    assert _row_dict(sp, q_br).get(u_hole, 0) == 0
    Z_ord = [u for u in Z_norm if u != u_hole] + [u_hole]
    z_pos = {u: c for c, u in enumerate(Z_ord)}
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
        c_pos = {u: c for c, u in enumerate(Cu)}
        buckets = {}
        partner = -1
        for r in rows:
            if r == q_br: continue
            pv = [0] * m_z; qv = [0] * m_a
            for idx in range(offs[r], offs[r + 1]):
                u = cols[idx]; v = vals[idx]
                zp = z_pos.get(u)
                if zp is not None: pv[zp] = v
                else:
                    cp = c_pos.get(u)
                    if cp is not None: qv[cp] = v
            for v in pv: assert v == 1 or v == -1
            for v in qv: assert v == 1 or v == -1
            tpv = tuple(pv); tqv = tuple(qv)
            if tqv[0] > 0: key = (tpv, tqv); side = 0
            else: key = (tpv, tuple(-x for x in tqv)); side = 1
            ent = buckets.get(key)
            if ent is None: buckets[key] = [[], []]; ent = buckets[key]
            ent[side].append((r, tpv, tqv))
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

    def build_gray_bitmask(mat_list, w_list, u_list, n_bits, nr_mask, is_z):
        n_st = 1 << n_bits; nr = len(mat_list)
        cur = [sum(mat_list[r]) for r in range(nr)]
        out = [None] * n_st; prev = 0; om = 0
        b2o = [1 << u_list[c] for c in range(n_bits)]
        exp_par = pz if is_z else pa
        thresh0 = (3 if (mixed and is_z) else (2 if mixed else (pz + 2)))
        for step in range(n_st):
            g = step ^ (step >> 1)
            if step:
                bit = (g ^ prev).bit_length() - 1
                if (g >> bit) & 1: sgn = -2; om |= b2o[bit]
                else: sgn = 2; om &= ~b2o[bit]
                for r in range(nr): cur[r] += sgn * mat_list[r][bit]
            prev = g
            f = 0; ab = bytearray(nr)
            ms = [0] * n_lev; hi = 0
            for r in range(nr):
                v = cur[r]; av = -v if v < 0 else v
                assert (av & 1) == exp_par
                ab[r] = av
                if av > t_thresh: f += w_list[r] * (av - t_thresh)
                if r < nr_mask:
                    if is_z:
                        hi += pz + (av - m_a if av > m_a else 0)
                    bit_r = 1 << r
                    for k in range(n_lev):
                        if av >= thresh0 + (k << 1): ms[k] |= bit_r
            out[step] = (f, bytes(ab), tuple(ms), hi, cur[-1], om)
        for r in range(nr):
            chk = mat_list[r][n_bits] + sum((-mat_list[r][c] if ((prev >> c) & 1) else mat_list[r][c]) for c in range(n_bits))
            assert chk == cur[r]
        return out

    z_per_g = [build_gray_bitmask(Ps_w[gi], Ws[gi], Z_ord, m_z - 1, len(Ws[gi]) - (1 if gi == ng - 1 else 0), True) for gi in range(ng)]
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
    del z_per_g
    Z.sort(key=lambda x: -x[0])

    A_grps = []; A_grps3 = []; full_a_masks = []; tot_w_grp = []; w0_grp = []; diff_grp = []
    for gi in range(ng):
        nr_m = len(Ws[gi]) - (1 if gi == ng - 1 else 0)
        ag = build_gray_bitmask(Qs_w[gi], Ws[gi], Cg[gi], m_a - 1, nr_m, False)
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

    def eval_sum_max(phi, pm, qm):
        s = phi
        if mixed:
            for k in range(n_lev): s += bc(pm[k] | qm[k])
            for k in range(n_lev - 1): s += bc(pm[k] | qm[k + 1])
        else:
            for k in range(n_lev): s += bc(pm[k] | qm[k]) << 1
        return s

    def eval_full_grp(fz, zp, pm, phi, ag_list, ag3, w_list, w0, diffs, gc):
        nr = len(w_list); best = -1; cnt = 0; mult = (0, 0); rep = 0; chk = 0
        if ag3 is not None and not diffs:
            p0, p1, p2 = pm; w2 = w0 << 1
            if mixed:
                for fa, _, q0, q1, q2, _, om_a in ag3:
                    if gc + 2 * (fz + fa) < best: break
                    chk += 1
                    val = w2 * (phi + bc(p0 | q0) + bc(p0 | q1) + bc(p1 | q1) + bc(p1 | q2) + bc(p2 | q2))
                    if val > best: best = val; cnt = 2; mult = (2, 0); rep = om_a
                    elif val == best: cnt += 2; mult = (mult[0] + 2, 0)
            else:
                for fa, ab_a, q0, q1, q2, _, om_a in ag3:
                    if gc + 2 * (fz + fa) < best: break
                    chk += 1
                    val = w2 * (phi + ((bc(p0 | q0) + bc(p1 | q1) + bc(p2 | q2)) << 1))
                    if val >= best:
                        zc = 0
                        for r in range(nr):
                            if zp[r] == ab_a[r]: zc += w2 if zp[r] == 0 else w0
                        if val > best: best = val; cnt = 2; mult = (2, zc); rep = om_a
                        else: cnt += 2; mult = _sc_add(mult, (2, zc))
        else:
            for fa, ab_a, qm, _, _, om_a in ag_list:
                if gc + 2 * (fz + fa) < best: break
                chk += 1
                s = w0 * eval_sum_max(phi, pm, qm)
                for r, dw in diffs:
                    p = zp[r]; q = ab_a[r]
                    s += dw * (p if p >= q else q)
                val = s << 1
                if val >= best:
                    if mixed:
                        if val > best: best = val; cnt = 2; mult = (2, 0); rep = om_a
                        else: cnt += 2; mult = (mult[0] + 2, 0)
                    else:
                        zc = 0
                        for r in range(nr):
                            if zp[r] == ab_a[r]: w = w_list[r]; zc += (w << 1) if zp[r] == 0 else w
                        if val > best: best = val; cnt = 2; mult = (2, zc); rep = om_a
                        else: cnt += 2; mult = _sc_add(mult, (2, zc))
        return best, cnt, mult, rep, chk

    lb_b = [-1] * nb
    w_last = Ws[ng - 1]; nr_last = len(w_last) - 1; w0_last = w0_grp[ng - 1]; diff_last = diff_grp[ng - 1]
    for zi in range(min(8, nz)):
        _, fs, abs_l, ms_l, hi_l, p_last, p_br, _ = Z[zi]
        s_pre = 0
        for gi in range(ng - 1):
            zp = abs_l[gi]; pm = ms_l[gi]; phi = hi_l[gi]; w0 = w0_grp[gi]; diffs = diff_grp[gi]; bq = -1
            for _, ab_a, qm, _, _, _ in A_grps[gi][:8]:
                s = w0 * eval_sum_max(phi, pm, qm)
                for r, dw in diffs: s += dw * (zp[r] if zp[r] >= ab_a[r] else ab_a[r])
                if (s << 1) > bq: bq = s << 1
            s_pre += bq
        zp_l = abs_l[ng - 1]; pm_l = ms_l[ng - 1]; phi_l = hi_l[ng - 1]
        for bi, bv in enumerate(all_b):
            bl = -1
            for _, ab_a, qm, _, q_last, _ in A_grps[ng - 1][:8]:
                s = w0_last * eval_sum_max(phi_l, pm_l, qm)
                for r, dw in diff_last: s += dw * (zp_l[r] if zp_l[r] >= ab_a[r] else ab_a[r])
                base = s << 1
                v1 = base + abs(p_last + q_last) + abs(bv + p_br - q_last)
                v2 = base + abs(p_last - q_last) + abs(bv + p_br + q_last)
                vv = v1 if v1 >= v2 else v2
                if vv > bl: bl = vv
            if s_pre + bl > lb_b[bi]: lb_b[bi] = s_pre + bl

    best_b = [-1] * nb; cnt_b = [0] * nb; mult_b = [(0, 0)] * nb; rep_b = [0] * nb
    z_chk = 0; ab_chk = 0; ag_last = A_grps[ng - 1]; fm_last = full_a_masks[ng - 1]; gc_last = g_const[ng - 1]
    for fz_tot, fs, abs_l, ms_l, hi_l, p_last, p_br, om_z in Z:
        ub_base = base_const + 2 * (fz_tot + sum_max_fa) + 1
        active_bi = [bi for bi in range(nb) if ub_base + abs_b[bi] >= lb_b[bi]]
        if not active_bi: break
        z_chk += 1
        s_pre = 0; c_pre = 1; mu_pre = (1, 0); r_pre = om_z
        rem_fz = fz_tot
        pruned_mid = False
        for gi in range(ng - 1):
            mg, cg, mug, rg, ckg = eval_full_grp(fs[gi], abs_l[gi], ms_l[gi], hi_l[gi], A_grps[gi], A_grps3[gi], Ws[gi], w0_grp[gi], diff_grp[gi], g_const[gi])
            ab_chk += ckg; s_pre += mg; c_pre *= cg; mu_pre = _sc_mul(mu_pre, mug); r_pre |= rg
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
            s = w0_last * eval_sum_max(phi_l, pm_l, qm)
            for r, dw in diff_last: s += dw * (zp_l[r] if zp_l[r] >= ab_a[r] else ab_a[r])
            base = s << 1
            t1a = p_last + q_last; a1a = -t1a if t1a < 0 else t1a; z1a = 1 if t1a == 0 else 0
            t2a = p_last - q_last; a2a = -t2a if t2a < 0 else t2a; z2a = 1 if t2a == 0 else 0
            zc = 0 if mixed else -1
            changed = False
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
                    m1 = (mu_pre[0], mu_pre[1] + zc + z1a + z1b)
                    if v1 > best_b[bi]:
                        best_b[bi] = v1; lb_b[bi] = v1; cnt_b[bi] = c_pre; mult_b[bi] = m1; rep_b[bi] = r_pre | om_a; changed = True
                    elif v1 == best_b[bi]:
                        cnt_b[bi] += c_pre; mult_b[bi] = _sc_add(mult_b[bi], m1)
                t2b = bv + p_br + q_last; a2b = -t2b if t2b < 0 else t2b
                v2 = s_pre + base + a2a + a2b
                if v2 >= lb_b[bi]:
                    if zc < 0:
                        zc = 0
                        for r in range(nr_last):
                            if zp_l[r] == ab_a[r]: w = w_last[r]; zc += (w << 1) if zp_l[r] == 0 else w
                    z2b = 1 if t2b == 0 else 0
                    m2 = (mu_pre[0], mu_pre[1] + zc + z2a + z2b)
                    if v2 > best_b[bi]:
                        best_b[bi] = v2; lb_b[bi] = v2; cnt_b[bi] = c_pre; mult_b[bi] = m2; rep_b[bi] = r_pre | (om_a ^ fm_last); changed = True
                    elif v2 == best_b[bi]:
                        cnt_b[bi] += c_pre; mult_b[bi] = _sc_add(mult_b[bi], m2)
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
        "n_groups": ng, "m_z": m_z, "m_a": m_a, "mixed_parity": mixed, "t_thresh": t_thresh,
        "collapsed_pairs_per_grp": [len(Ws[gi]) for gi in range(ng)],
        "z_checked": z_chk, "z_total_canon": nz, "ab_grp_checks": ab_chk,
    }


def exact_multilevel_hc_side(sp, top_csize, active_indices, D_hc, t_kgrp):
    """Unified exact solver for BOTH B (D_hc=5, 6-level bridge, T_17) and C (D_hc=6, 7-level bridge, T_17)!"""
    offs, cols, vals = sp
    k_top = len(top_csize); n_gr = len(offs) - 1
    n_levels = D_hc + 2
    K_by_sz = {}
    K_top_cat = []
    max_pow = 1 << (D_hc + 1)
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

    bk, npat_top = _gray_enum_bucket_weighted(sp, levels[n_levels - 1], Qs[n_levels - 1], qbrs, act_pos)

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
            if ent is None or tot > ent[0]: nbk[(p, nbr)] = [tot, c_p * ck, _sc_mul(mu_p, muk), r_p | rk]
            elif tot == ent[0]: ent[1] += c_p * ck; ent[2] = _sc_add(ent[2], _sc_mul(mu_p, muk))
    bk = nbk
    del dk_res
    gc.collect()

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
                    if ent is None or tot > ent[0]: nbk[(p, nbr)] = [tot, c_p * cd, _sc_mul(mu_p, mud), r_p | rd_m]
                    elif tot == ent[0]: ent[1] += c_p * cd; ent[2] = _sc_add(ent[2], _sc_mul(mu_p, mud))
            bk = nbk
        else:
            n_act = 1 << len(active_indices)
            max_v = [-1] * n_act; cnt_v = [0] * n_act; mult_v = [(0, 0)] * n_act; rep_m = [0] * n_act
            for (p_prev, br), (m_p, c_p, mu_p, r_p) in bk.items():
                for sh in (0, 1):
                    md, cd, mud, rd_m = hd_res[(br[0], sh)]
                    tot = m_p + md; p = p_prev | (hd_bit if sh else 0)
                    if tot > max_v[p]:
                        max_v[p] = tot; cnt_v[p] = c_p * cd; mult_v[p] = _sc_mul(mu_p, mud); rep_m[p] = r_p | rd_m
                    elif tot == max_v[p]:
                        cnt_v[p] += c_p * cd; mult_v[p] = _sc_add(mult_v[p], _sc_mul(mu_p, mud))

    hc_infos.reverse()
    info = {
        "bridge_levels": n_levels - 1,
        "hc_cascade_depth": D_hc,
        "k_levels": [len(lv) for lv in levels],
        "q_levels": [len(q) for q in Qs],
        "q_br": [1] * (n_levels - 1),
        "t17_unique_collapsed_patterns": npat_top,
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

    # Self-test 3: Density-sorted sparse incremental _gray_enum_bucket_weighted + _merge_buckets vs direct 2^k on 15-leaf Cherry-Bridge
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
    bk1_15, _ = _gray_enum_bucket_weighted(spB15, K1_15, Q1_15, Qbr15, ap15)
    bk2_15, _ = _gray_enum_bucket_weighted(spB15, K2_15, Q2_15, Qbr15, ap15)
    m15 = _merge_buckets(bk1_15, bk2_15, 0, 0, [], [])
    for mk in range(8):
        sx = [(-1 if ((mk >> i) & 1) else 1) for i in range(3)]
        tot = 0; zc = 0
        for q in range(11):
            s = sum(sx[u] * v for u, v in _row_dict(spB15, q).items())
            if s == 0: zc += 1
            else: tot += abs(s)
        assert [m15[(mk, ())][0], m15[(mk, ())][1], _sc_to_int(m15[(mk, ())][2])] == [tot, 1, 1 << zc]

    # Self-test 4: Constant-Sign Dominance Hadamard-Cauchy (H_16 Case 1 & Case 2 AND Paley H_68!) vs FULL brute force!
    H16 = [[1]]
    while len(H16) < 16: H16 = [r + r for r in H16] + [r + [-x for x in r] for r in H16]
    for mat_H, m_n, q_sw in ((H16, 8, 3), (H16, 6, 4), (_H68, 7, 3)):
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
        ubs = list(range(-4, 5))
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
        for key in bf: assert (hc_res[key][0], hc_res[key][1], _sc_to_int(hc_res[key][2])) == tuple(bf[key])

    # Self-test 5: Bitmask-accelerated k-group +-paired (even (4,2), odd (5,3), AND mixed odd-even (5,4) & 5-OR (7,6)!) vs FULL brute force!
    H8 = [[1]]
    while len(H8) < 8: H8 = [r + r for r in H8] + [r + [-x for x in r] for r in H8]
    for mz_t, ma_t, ng_t, t_th in ((4, 2, 3, 1), (5, 3, 2, 1), (5, 4, 2, 2), (7, 6, 1, 2)):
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
        kg_res, u_hk, _ = _exact_kgroup_paired(sp_kg, list(range(mz_t)), c_grps, q_grps, tot_rows - 1, {mz_t - 1}, ubs_k, t_th)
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
        for key in bfk: assert (kg_res[key][0], kg_res[key][1], _sc_to_int(kg_res[key][2])) == tuple(bfk[key])

    # Self-test 6: 255-leaf (16x16-1) CSR sparse dual block vs full 254x254 H AND Fenwick vs direct O(n^2) inversions!
    def mk_bal_s(xs):
        if len(xs) == 1: return str(xs[0])
        m = len(xs) >> 1; return "(" + mk_bal_s(xs[:m]) + "," + mk_bal_s(xs[m:]) + ")"
    L255 = mk_bal_s([mk_bal_s([r * 16 + c for c in range(16 - (1 if r == 15 else 0))]) for r in range(16)]) + ";"
    R255 = mk_bal_s([mk_bal_s([r * 16 + c for r in range(16 - (1 if c == 15 else 0))]) for c in range(16)]) + ";"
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
        "n15_sparse_gray_bridge_exact": True,
        "h16_and_paley68_hc_vs_bruteforce_exact": True,
        "kgroup_same_and_mixed_5or_bitmask_vs_bruteforce_exact": True,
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

    # Exact set-theoretic proof of ALL 5,597,269,585,089 graft-graft zeros!
    seen = bytearray(R_DIM * C_DIM)
    for x in range(N_LEAVES):
        idx = row_of[x] * C_DIM + col_of[x]
        assert seen[idx] == 0; seen[idx] = 1
    vacant = [(r, c) for r in range(R_DIM) for c in range(C_DIM) if seen[r * C_DIM + c] == 0]
    assert len(vacant) == 1
    hr, hc = vacant[0]
    del seen

    spB, topL_lrm, topL_rrm, topL_urm, topL_csize, nzB, same_col = build_sparse_dual_csr(
        topL, frL, lL, riL, R_DIM, frR, grR, lR, riR, lfR, row_of
    )
    spC, topR_lcm, topR_rcm, topR_ucm, topR_csize, nzC, same_row = build_sparse_dual_csr(
        topR, frR, lR, riR, C_DIM, frL, grL, lL, riL, lfL, col_of
    )
    del row_of, col_of
    gc.collect()

    # Exact A (1,087 x 2,175): verify active support & rank-1 entries via BOTH grid occupancy AND full 2,367,487-bit leaf bitmasks!
    kL = len(topL); kR = len(topR); ngL = len(grL); ngR = len(grR)
    bc = int.bit_count
    actL = [ui for ui in range(kL) if (topL_urm[ui] >> hr) & 1]
    actR = [vi for vi in range(kR) if (topR_ucm[vi] >> hc) & 1]
    assert len(actL) == 11 and len(actR) == 12

    A_act = [[0] * len(actR) for _ in range(len(actL))]
    a_zeros = 0; off_pairs = 0
    actL_pos = {u: i for i, u in enumerate(actL)}
    actR_pos = {v: j for j, v in enumerate(actR)}
    r_info = [(bc(topR_lcm[vi]), bc(topR_rcm[vi]), (topR_lcm[vi] >> hc) & 1, (topR_rcm[vi] >> hc) & 1, actR_pos.get(vi, -1)) for vi in range(kR)]
    for ui in range(kL):
        ra = topL_lrm[ui]; rb = topL_rrm[ui]
        na = bc(ra); nb = bc(rb); ha = (ra >> hr) & 1; hb = (rb >> hr) & 1
        piL_idx = actL_pos.get(ui, -1)
        for nc, nd, hci, hdi, piR_idx in r_info:
            ac = na * nc - (ha & hci); bd = nb * nd - (hb & hdi)
            ad = na * nd - (ha & hdi); bcv = nb * nc - (hb & hci)
            det = ac * bd - ad * bcv
            off_pairs += ac * bd + ad * bcv
            if piL_idx >= 0 and piR_idx >= 0:
                A_act[piL_idx][piR_idx] = det
            else:
                assert det == 0; a_zeros += 1
    del r_info, topL_lrm, topL_rrm, topL_urm, topR_lcm, topR_rcm, topR_ucm
    pairs = (N_LEAVES * (N_LEAVES - 1)) // 2
    assert same_row + same_col + off_pairs == pairs

    # Cross-check ALL 11 x 12 = 132 active entries of A via FULL 2,367,487-bit leaf bitmasks (O(N) bytearray -> int)!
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
    gc.collect()

    # Exact certification of B (D_hc=5, 6-level bridge, T_17) and C (D_hc=6, 7-level bridge, T_17)!
    maxB, cntB, multB, repX, infoB = exact_multilevel_hc_side(spB, topL_csize, actL, 5, 2)
    gc.collect()
    maxC, cntC, multC, repY, infoC = exact_multilevel_hc_side(spC, topR_csize, actR, 6, 2)
    gc.collect()

    # Exact lossless rank-1 grouped (sx, sy) combination over ALL 2,048 x 4,096 active top-top states!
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
        elif mb == ent[0]: ent[1] += cntB[pL]; ent[2] = _sc_add(ent[2], multB[pL])
    grpR = {}
    for pR in range(nR):
        sy = sum((-wR[j] if ((pR >> j) & 1) else wR[j]) for j in range(len(actR)))
        mc = maxC[pR]; ent = grpR.get(sy)
        if ent is None or mc > ent[0]: grpR[sy] = [mc, cntC[pR], multC[pR], pR]
        elif mc == ent[0]: ent[1] += cntC[pR]; ent[2] = _sc_add(ent[2], multC[pR])

    maxG = -10**18; ties = 0; total_min_sc = (0, 0); best_pL = 0; best_pR = 0
    for sx, (mb, cb, mub, pL) in grpL.items():
        sl = s0 * sx
        for sy, (mc, cc, muc, pR) in grpR.items():
            G = sl * sy + mb + mc
            if G > maxG:
                maxG = G; ties = cb * cc; total_min_sc = _sc_mul(mub, muc); best_pL = pL; best_pR = pR
            elif G == maxG:
                ties += cb * cc; total_min_sc = _sc_add(total_min_sc, _sc_mul(mub, muc))
    total_min = _sc_to_int(total_min_sc)

    assert (pairs - maxG) % 2 == 0
    crt = (pairs - maxG) // 2
    assert maxG == EXPECTED_MAX_G and crt == EXPECTED_CRT

    # Constructive attainment check: reconstruct (s*, t*), verify (s*)^T H t* == maxG, materialize (piL, piR), check 4,734,973 clades & Fenwick!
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
    del spB, offsB, colsB, valsB
    offsC, colsC, valsC = spC
    sg_L = array.array("b", [0]) * ngL; sum_C = 0
    for pi in range(ngL):
        s = 0
        for i in range(offsC[pi], offsC[pi + 1]): s += sy[colsC[i]] * valsC[i]
        sg_L[pi] = 1 if s >= 0 else -1
        sum_C += s if s >= 0 else -s
    del spC, offsC, colsC, valsC
    gc.collect()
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
    del ordL, szL, ordR, szR, lL, riL, lfL, lR, riR, lfR, sg_L, sg_R
    gc.collect()
    inv_crt = inversions_fenwick(piL, piR)
    assert inv_crt == crt
    h_piL = hash_perm(piL); h_piR = hash_perm(piR)

    tm_str = str(total_min)
    record = {
        "n": N_LEAVES,
        "prime_form": "17^2 * 2^13 - 1 = 2,367,487",
        "grid": "1088x2176",
        "vacant_cells": 1,
        "vacant_coord": [hr, hc],
        "matching": "identity (0..2367486)",
        "left_newick_bytes": nL_bytes,
        "right_newick_bytes": nR_bytes,
        "left_newick_sha256": hL_nwk,
        "right_newick_sha256": hR_nwk,
        "attaining_pi_L_sha256": h_piL,
        "attaining_pi_R_sha256": h_piR,
        "witness_spec": {
            "d5_b_p_hex": D5_B_P_HEX,
            "d5_b_q_hex": D5_B_Q_HEX,
            "d6_c_p_hex": D6_C_P_HEX,
            "d6_c_q_hex": D6_C_Q_HEX,
            "t17_b_spec": T17_B_SPEC,
            "t17_b_hole": T17_B_HOLE,
            "t17_c_spec": T17_C_SPEC,
            "t17_c_hole": T17_C_HOLE,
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
        "bridge_6hc_C": infoC,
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
