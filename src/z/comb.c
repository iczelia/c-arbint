/*  Copyright (C) 2026 Kamila Szewczyk

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as published
    by the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

#include "z/z.h"

static INLINE int arb_popc64(u64 x) {
#if LB == 64
  return arb_popc(x);
#else
  return arb_popc((limb) x) + arb_popc((limb) (x >> 32));
#endif
}

static const u64 FAC[21] = {
  UINT64_C(1), UINT64_C(1), UINT64_C(2), UINT64_C(6), UINT64_C(24),
  UINT64_C(120), UINT64_C(720), UINT64_C(5040), UINT64_C(40320),
  UINT64_C(362880), UINT64_C(3628800), UINT64_C(39916800), UINT64_C(479001600),
  UINT64_C(6227020800), UINT64_C(87178291200), UINT64_C(1307674368000),
  UINT64_C(20922789888000), UINT64_C(355687428096000),
  UINT64_C(6402373705728000), UINT64_C(121645100408832000),
  UINT64_C(2432902008176640000)
};

static const u64 ODDFAC[68] = {
  UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x3), UINT64_C(0x3),
  UINT64_C(0xf), UINT64_C(0x2d), UINT64_C(0x13b), UINT64_C(0x13b),
  UINT64_C(0xb13), UINT64_C(0x375f), UINT64_C(0x26115), UINT64_C(0x7233f),
  UINT64_C(0x5cca33), UINT64_C(0x2898765), UINT64_C(0x260eeeeb),
  UINT64_C(0x260eeeeb), UINT64_C(0x286fddd9b), UINT64_C(0x16beecca73),
  UINT64_C(0x1b02b930689), UINT64_C(0x870d9df20ad), UINT64_C(0xb141df4dae31),
  UINT64_C(0x79dd498567c1b), UINT64_C(0xaf2e19afc5266d),
  UINT64_C(0x20d8a4d0f4f7347), UINT64_C(0x335281867ec241ef),
  UINT64_C(0x9b3093d46fdd5923), UINT64_C(0x5e1f9767cc5866b1),
  UINT64_C(0x92dd23d6966aced7), UINT64_C(0xa30d0f4f0a196e5b),
  UINT64_C(0x8dc3e5a1977d7755), UINT64_C(0x2ab8ce915831734b),
  UINT64_C(0x2ab8ce915831734b), UINT64_C(0x81d2a0bc5e5fdcab),
  UINT64_C(0x9efcac82445da75b), UINT64_C(0xbc8b95cf58cde171),
  UINT64_C(0xa0e8444a1f3cecf9), UINT64_C(0x4191deb683ce3ffd),
  UINT64_C(0xddd3878bc84ebfc7), UINT64_C(0xcb39a64b83ff3751),
  UINT64_C(0xf8203f7993fc1495), UINT64_C(0xbd2a2a78b35f4bdd),
  UINT64_C(0x84757be6b6d13921), UINT64_C(0x3fbbcfc0b524988b),
  UINT64_C(0xbd11ed47c8928df9), UINT64_C(0x3c26b59e41c2f4c5),
  UINT64_C(0x677a5137e883fdb3), UINT64_C(0xff74e943b03b93dd),
  UINT64_C(0xfe5ebbcb10b2bb97), UINT64_C(0xb021f1de3235e7e7),
  UINT64_C(0x33509eb2e743a58f), UINT64_C(0x390f9da41279fb7d),
  UINT64_C(0xe5cb0154f031c559), UINT64_C(0x93074695ba4ddb6d),
  UINT64_C(0x81c471caa636247f), UINT64_C(0xe1347289b5a1d749),
  UINT64_C(0x286f21c3f76ce2ff), UINT64_C(0xbe84a2173e8ac7),
  UINT64_C(0x1595065ca215b88b), UINT64_C(0xf95877595b018809),
  UINT64_C(0x9c2efe3c5516f887), UINT64_C(0x373294604679382b),
  UINT64_C(0xaf1ff7a888adcd35), UINT64_C(0x18ddf279a2c5800b),
  UINT64_C(0x18ddf279a2c5800b), UINT64_C(0x505a90e2542582cb),
  UINT64_C(0x5bacad2cd8d5dc2b), UINT64_C(0xfe3152bcbff89f41)
};

static const u64 ODDFAC_INV[68] = {
  UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0xaaaaaaaaaaaaaaab),
  UINT64_C(0xaaaaaaaaaaaaaaab), UINT64_C(0xeeeeeeeeeeeeeeef),
  UINT64_C(0x4fa4fa4fa4fa4fa5), UINT64_C(0x2ff2ff2ff2ff2ff3),
  UINT64_C(0x2ff2ff2ff2ff2ff3), UINT64_C(0x938cc70553e3771b),
  UINT64_C(0xb71c27cddd93e49f), UINT64_C(0xb38e3229fcdee63d),
  UINT64_C(0xe684bb63544a4cbf), UINT64_C(0xc2f684917ca340fb),
  UINT64_C(0xf747c9cba417526d), UINT64_C(0xbb26eb51d7bd49c3),
  UINT64_C(0xbb26eb51d7bd49c3), UINT64_C(0xb0a7efb985294093),
  UINT64_C(0xbe4b8c69f259eabb), UINT64_C(0x6854d17ed6dc4fb9),
  UINT64_C(0xe1aa904c915f4325), UINT64_C(0x3b8206df131cead1),
  UINT64_C(0x79c6009fea76fe13), UINT64_C(0xd8c5d381633cd365),
  UINT64_C(0x4841f12b21144677), UINT64_C(0x4a91ff68200b0d0f),
  UINT64_C(0x8f9513a58c4f9e8b), UINT64_C(0x2b3e690621a42251),
  UINT64_C(0x4f520f00e03c04e7), UINT64_C(0x2edf84ee600211d3),
  UINT64_C(0xadcaa2764aaacdfd), UINT64_C(0x161f4f9033f4fe63),
  UINT64_C(0x161f4f9033f4fe63), UINT64_C(0xbada2932ea4d3e03),
  UINT64_C(0xcec189f3efaa30d3), UINT64_C(0xf7475bb68330bf91),
  UINT64_C(0x37eb7bf7d5b01549), UINT64_C(0x46b35660a4e91555),
  UINT64_C(0xa567c12d81f151f7), UINT64_C(0x4c724007bb2071b1),
  UINT64_C(0xf4a0cce58a016bd), UINT64_C(0xfa21068e66106475),
  UINT64_C(0x244ab72b5a318ae1), UINT64_C(0x366ce67e080d0f23),
  UINT64_C(0xd666fdae5dd2a449), UINT64_C(0xd740ddd0acc06a0d),
  UINT64_C(0xb050bbbb28e6f97b), UINT64_C(0x70b003fe890a5c75),
  UINT64_C(0xd03aabff83037427), UINT64_C(0x13ec4ca72c783bd7),
  UINT64_C(0x90282c06afdbd96f), UINT64_C(0x4414ddb9db4a95d5),
  UINT64_C(0xa2c68735ae6832e9), UINT64_C(0xbf72d71455676665),
  UINT64_C(0xa8469fab6b759b7f), UINT64_C(0xc1e55b56e606caf9),
  UINT64_C(0x40455630fc4a1cff), UINT64_C(0x120a7b0046d16f7),
  UINT64_C(0xa7c3553b08faef23), UINT64_C(0x9f0bfd1b08d48639),
  UINT64_C(0xa433ffce9a304d37), UINT64_C(0xa22ad1d53915c683),
  UINT64_C(0xcb6cbc723ba5dd1d), UINT64_C(0x547fb1b8ab9d0ba3),
  UINT64_C(0x547fb1b8ab9d0ba3), UINT64_C(0x8f15a826498852e3),
  UINT64_C(0x32e1a03f38880283), UINT64_C(0x3de4cce63283f0c1)
};

#if LB == 64
#define BIN_W 4
static const u64 ODDFAC_INVW[132][BIN_W] = {
  { UINT64_C(0x1), UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0x1), UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0x1), UINT64_C(0x0), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0xaaaaaaaaaaaaaaab), UINT64_C(0xaaaaaaaaaaaaaaaa),
    UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0xaaaaaaaaaaaaaaaa) },
  { UINT64_C(0xaaaaaaaaaaaaaaab), UINT64_C(0xaaaaaaaaaaaaaaaa),
    UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0xaaaaaaaaaaaaaaaa) },
  { UINT64_C(0xeeeeeeeeeeeeeeef), UINT64_C(0xeeeeeeeeeeeeeeee),
    UINT64_C(0xeeeeeeeeeeeeeeee), UINT64_C(0xeeeeeeeeeeeeeeee) },
  { UINT64_C(0x4fa4fa4fa4fa4fa5), UINT64_C(0xa4fa4fa4fa4fa4fa),
    UINT64_C(0xfa4fa4fa4fa4fa4f), UINT64_C(0x4fa4fa4fa4fa4fa4) },
  { UINT64_C(0x2ff2ff2ff2ff2ff3), UINT64_C(0xf2ff2ff2ff2ff2ff),
    UINT64_C(0xff2ff2ff2ff2ff2f), UINT64_C(0x2ff2ff2ff2ff2ff2) },
  { UINT64_C(0x2ff2ff2ff2ff2ff3), UINT64_C(0xf2ff2ff2ff2ff2ff),
    UINT64_C(0xff2ff2ff2ff2ff2f), UINT64_C(0x2ff2ff2ff2ff2ff2) },
  { UINT64_C(0x938cc70553e3771b), UINT64_C(0x3771affe8e21c5aa),
    UINT64_C(0x1c5aa938cc70553e), UINT64_C(0x553e3771affe8e2) },
  { UINT64_C(0xb71c27cddd93e49f), UINT64_C(0xd7e389994fa05abb),
    UINT64_C(0x9f45550b5c167772), UINT64_C(0x110c717d2332e93) },
  { UINT64_C(0xb38e3229fcdee63d), UINT64_C(0x5971c6b0d8b17c9c),
    UINT64_C(0xe7aaaa3f11950ad), UINT64_C(0x7475e38dcd4a7899) },
  { UINT64_C(0xe684bb63544a4cbf), UINT64_C(0x7325ece59d907ede),
    UINT64_C(0x4d38e36a5b31ae4), UINT64_C(0xd17ca12f446e2833) },
  { UINT64_C(0xc2f684917ca340fb), UINT64_C(0x92b425ea47327fe9),
    UINT64_C(0x9de8e38e0cbf0211), UINT64_C(0x377fbda12ca60317) },
  { UINT64_C(0xf747c9cba417526d), UINT64_C(0xa73e4e8f2ebe1245),
    UINT64_C(0x8445d75d6f89004b), UINT64_C(0x9a36d1f27417b74c) },
  { UINT64_C(0xbb26eb51d7bd49c3), UINT64_C(0x2d486ba3253fdf15),
    UINT64_C(0xb37c1f6ca1092227), UINT64_C(0x3d7b1f1029df729e) },
  { UINT64_C(0xbb26eb51d7bd49c3), UINT64_C(0x2d486ba3253fdf15),
    UINT64_C(0xb37c1f6ca1092227), UINT64_C(0x3d7b1f1029df729e) },
  { UINT64_C(0xb0a7efb985294093), UINT64_C(0xa84f8ddc6b9a586a),
    UINT64_C(0x64e92f0663d35c5c), UINT64_C(0x3fda10e2d5496118) },
  { UINT64_C(0xbe4b8c69f259eabb), UINT64_C(0xf641ba6dd3112644),
    UINT64_C(0x7cfd7700b5c226b4), UINT64_C(0x78df5735a5ebb574) },
  { UINT64_C(0x6854d17ed6dc4fb9), UINT64_C(0xff7cb8f84e7a2a6f),
    UINT64_C(0x8d50b56bd3abe716), UINT64_C(0x2ec862e7e04fc62e) },
  { UINT64_C(0xe1aa904c915f4325), UINT64_C(0x3318f1cb42e53baf),
    UINT64_C(0x4f768aaf2a55949e), UINT64_C(0xd62813c7f9a98e09) },
  { UINT64_C(0x3b8206df131cead1), UINT64_C(0x7025c25f032f7cbf),
    UINT64_C(0x40bc80823ef7e281), UINT64_C(0x6bb8c3fd550812f4) },
  { UINT64_C(0x79c6009fea76fe13), UINT64_C(0xf2ec28f15d61686e),
    UINT64_C(0x9185800bd72dcec5), UINT64_C(0x66e2405cd92f478a) },
  { UINT64_C(0xd8c5d381633cd365), UINT64_C(0x2bf401c7b625a05d),
    UINT64_C(0xf010ef4e6d878e8e), UINT64_C(0xf9a885d1492c053) },
  { UINT64_C(0x4841f12b21144677), UINT64_C(0x63fc0097e761e01f),
    UINT64_C(0xa55afa6f79d7da2f), UINT64_C(0xafde2d745c30eac6) },
  { UINT64_C(0x4a91ff68200b0d0f), UINT64_C(0xb21451f1989d83d8),
    UINT64_C(0x69d3d37a8b6b6ce), UINT64_C(0x6d6f497f88cec1b6) },
  { UINT64_C(0x8f9513a58c4f9e8b), UINT64_C(0xdb2cb39f80c1dd5),
    UINT64_C(0x9e0c1866be357086), UINT64_C(0x1c1c40bb0a860ee6) },
  { UINT64_C(0x2b3e690621a42251), UINT64_C(0x4c5bf4905e853083),
    UINT64_C(0x77a1a216c4aca55a), UINT64_C(0xb530742cda76be2e) },
  { UINT64_C(0x4f520f00e03c04e7), UINT64_C(0x2f7ad9cb7b379937),
    UINT64_C(0x11171727d2f4179f), UINT64_C(0xd0bdc7741f3588e2) },
  { UINT64_C(0x2edf84ee600211d3), UINT64_C(0x134adb5f4ade9b5a),
    UINT64_C(0x1b12738e9d57dd81), UINT64_C(0x82c8c041cc1c542b) },
  { UINT64_C(0xadcaa2764aaacdfd), UINT64_C(0x78c0b94a9e975fb0),
    UINT64_C(0xbd89c36fe85b30e6), UINT64_C(0xb362b77bda6849e0) },
  { UINT64_C(0x161f4f9033f4fe63), UINT64_C(0x9048480aaa46f292),
    UINT64_C(0xf59916d20fc0e08b), UINT64_C(0x164d81ca3055f1dd) },
  { UINT64_C(0x161f4f9033f4fe63), UINT64_C(0x9048480aaa46f292),
    UINT64_C(0xf59916d20fc0e08b), UINT64_C(0x164d81ca3055f1dd) },
  { UINT64_C(0xbada2932ea4d3e03), UINT64_C(0xdd959593b7958b3a),
    UINT64_C(0xc961badf93df0e8f), UINT64_C(0x1030e4e718bcc944) },
  { UINT64_C(0xcec189f3efaa30d3), UINT64_C(0x85814508b072355d),
    UINT64_C(0xedba7467812b3d17), UINT64_C(0xd3c6a40d980b1ae5) },
  { UINT64_C(0xf7475bb68330bf91), UINT64_C(0x62e66fafca86eb94),
    UINT64_C(0x6cad02036e3fa6e), UINT64_C(0xc438e01da5422557) },
  { UINT64_C(0x37eb7bf7d5b01549), UINT64_C(0x60527e2ffa0efdbb),
    UINT64_C(0x561688e7228b1bd3), UINT64_C(0x87948aadf5eae7b4) },
  { UINT64_C(0x46b35660a4e91555), UINT64_C(0x9ad1cc0f226f1b9d),
    UINT64_C(0xcaf9b0ac4d0aadb9), UINT64_C(0xe7fd18813dff6e0b) },
  { UINT64_C(0xa567c12d81f151f7), UINT64_C(0x159f40a27b13524b),
    UINT64_C(0x7678ee59e91b8268), UINT64_C(0xfebc7a8d89fff851) },
  { UINT64_C(0x4c724007bb2071b1), UINT64_C(0xf9fd84f0794f43c0),
    UINT64_C(0x9a0319cdcae672ee), UINT64_C(0x833fe8e2cf069036) },
  { UINT64_C(0xf4a0cce58a016bd), UINT64_C(0x9865e7634b7640c0),
    UINT64_C(0x52009ec2c22e16fc), UINT64_C(0xb3d994fa2967b671) },
  { UINT64_C(0xfa21068e66106475), UINT64_C(0xd8027c471ad0eed8),
    UINT64_C(0xc9ce105c2a33134a), UINT64_C(0x4f503bd4267929e9) },
  { UINT64_C(0x244ab72b5a318ae1), UINT64_C(0x22aac8f73209f2fe),
    UINT64_C(0x2e2e624d881ad028), UINT64_C(0x3489ea77d111f5ce) },
  { UINT64_C(0x366ce67e080d0f23), UINT64_C(0xeef21c7cd189295f),
    UINT64_C(0x5a6055a28c187000), UINT64_C(0x138c9eaf8f482bd) },
  { UINT64_C(0xd666fdae5dd2a449), UINT64_C(0xfe7319dccd3b03c2),
    UINT64_C(0xc265d93d528ddba2), UINT64_C(0x747986b8452d803f) },
  { UINT64_C(0xd740ddd0acc06a0d), UINT64_C(0xf496780a9878c731),
    UINT64_C(0xcb6e5a292f587c58), UINT64_C(0xad414742ac34360c) },
  { UINT64_C(0xb050bbbb28e6f97b), UINT64_C(0x4d6ab74e5fac352e),
    UINT64_C(0xe7741a2e4ff8b77e), UINT64_C(0xe6243ac01dbf7cc8) },
  { UINT64_C(0x70b003fe890a5c75), UINT64_C(0xe669c289d6760c06),
    UINT64_C(0x97fd0600fc4134ec), UINT64_C(0xf48e634ae5661de3) },
  { UINT64_C(0xd03aabff83037427), UINT64_C(0x4ccdeb83477caeac),
    UINT64_C(0xdd545755a96b11a4), UINT64_C(0xfc2f766e4c775f4b) },
  { UINT64_C(0x13ec4ca72c783bd7), UINT64_C(0xa8c048b9894baff9),
    UINT64_C(0xbb5fc316a56aacc4), UINT64_C(0x8288ce2c0c026fa8) },
  { UINT64_C(0x90282c06afdbd96f), UINT64_C(0x10fd738c8a9ca0a3),
    UINT64_C(0x8c9d6e341b18bf3b), UINT64_C(0x2e2e6ea59a1493d3) },
  { UINT64_C(0x4414ddb9db4a95d5), UINT64_C(0xe2372a6c2adfef12),
    UINT64_C(0xfdbccff6fb82feba), UINT64_C(0x5b422a538f91f8db) },
  { UINT64_C(0xa2c68735ae6832e9), UINT64_C(0x602ba0cd3e5ffeb2),
    UINT64_C(0x75fad4eb9d31760e), UINT64_C(0x697b3e55326db0ae) },
  { UINT64_C(0xbf72d71455676665), UINT64_C(0x1ecbb0ebb8b95bbf),
    UINT64_C(0x97f63dfac900eee8), UINT64_C(0x28a1b8b92797ce33) },
  { UINT64_C(0xa8469fab6b759b7f), UINT64_C(0x3a078b4b19cdf9ea),
    UINT64_C(0x64716a9782b42ec6), UINT64_C(0x276e493643d6370b) },
  { UINT64_C(0xc1e55b56e606caf9), UINT64_C(0x8809723ddfe329c7),
    UINT64_C(0x305f272ca549181f), UINT64_C(0x214c7a596c49b687) },
  { UINT64_C(0x40455630fc4a1cff), UINT64_C(0xa5b834e4448e2a8a),
    UINT64_C(0xe256bc74179cba4d), UINT64_C(0x7278a3c3a1c16337) },
  { UINT64_C(0x120a7b0046d16f7), UINT64_C(0x733024db9569cada),
    UINT64_C(0xa129f1575ebae3d4), UINT64_C(0xe70f971565a513b4) },
  { UINT64_C(0xa7c3553b08faef23), UINT64_C(0x301c2494d02fc933),
    UINT64_C(0x8124c1b3908207db), UINT64_C(0x7ab9eaba1dfcdd5e) },
  { UINT64_C(0x9f0bfd1b08d48639), UINT64_C(0x8ba9b284b116813d),
    UINT64_C(0x68721a7ecc11e81), UINT64_C(0x1c1d2f5e45ee9747) },
  { UINT64_C(0xa433ffce9a304d37), UINT64_C(0x80c70be6b678f78c),
    UINT64_C(0x88f7f12d540cdfe6), UINT64_C(0x12f0e10648edc5d1) },
  { UINT64_C(0xa22ad1d53915c683), UINT64_C(0xf9b7b8d9d0a1755e),
    UINT64_C(0xfe0c7543e4003607), UINT64_C(0x4f7d64d3081839) },
  { UINT64_C(0xcb6cbc723ba5dd1d), UINT64_C(0x315881d57a57c9fa),
    UINT64_C(0xdee7a0af9c0001be), UINT64_C(0x210ad27f1f94e801) },
  { UINT64_C(0x547fb1b8ab9d0ba3), UINT64_C(0xcf94723e57f5c9a),
    UINT64_C(0xf348c188e1f7df85), UINT64_C(0xd7e3ba32c79cc6ba) },
  { UINT64_C(0x547fb1b8ab9d0ba3), UINT64_C(0xcf94723e57f5c9a),
    UINT64_C(0xf348c188e1f7df85), UINT64_C(0xd7e3ba32c79cc6ba) },
  { UINT64_C(0x8f15a826498852e3), UINT64_C(0x6a89be23ff979ef6),
    UINT64_C(0xdc5bb4354e4ea4ea), UINT64_C(0xf2302dd55c755c3) },
  { UINT64_C(0x32e1a03f38880283), UINT64_C(0xa623344eaaa780f0),
    UINT64_C(0x92505acb4ff2de35), UINT64_C(0xbaa3f854486ae391) },
  { UINT64_C(0x3de4cce63283f0c1), UINT64_C(0x11c3641fbdc55da0),
    UINT64_C(0x563e556a32dd6a7b), UINT64_C(0xe437f09a18019869) },
  { UINT64_C(0x5dfe6667e4da95b1), UINT64_C(0x97a214f2ceed7dfa),
    UINT64_C(0x414ef5f7302b2461), UINT64_C(0xe03f869fa70f2715) },
  { UINT64_C(0xfda6eeeef479e47d), UINT64_C(0x1c2b291d7d6f093e),
    UINT64_C(0x9cc5c833d0775992), UINT64_C(0x3ae6f31c48e9f56f) },
  { UINT64_C(0xf14de991cc7882df), UINT64_C(0x42a225bf0395754a),
    UINT64_C(0x3efe562d5dba4463), UINT64_C(0xce7ba08bc791a7ed) },
  { UINT64_C(0xe68db79247630ca9), UINT64_C(0x74519b92ea6aab1d),
    UINT64_C(0xeb40e0c357daf625), UINT64_C(0x14efb68afb997cf4) },
  { UINT64_C(0xa7d6db8207ee8fa1), UINT64_C(0x9b25831052ef6858),
    UINT64_C(0xe14018f942a68d20), UINT64_C(0x57a8db64c69f46c5) },
  { UINT64_C(0x255e1f0fcf034499), UINT64_C(0x805f32e42b37e1de),
    UINT64_C(0x76cfc83b862c5d1c), UINT64_C(0x716b84c241d81984) },
  { UINT64_C(0xc9a8990e43dd7e65), UINT64_C(0xf5a1b5446fdeea6d),
    UINT64_C(0xa258a48bfcb51745), UINT64_C(0x5d02e7e99313ada9) },
  { UINT64_C(0x3279b6f289702e0f), UINT64_C(0x40b71011faaa39bd),
    UINT64_C(0x466e68980d9c03b9), UINT64_C(0xa51484cc80411d9f) },
  { UINT64_C(0xe7b5905d9b71b195), UINT64_C(0x979dd86cbc59cd24),
    UINT64_C(0x399a05814415af5a), UINT64_C(0x8f6cde9180036d59) },
  { UINT64_C(0x3025ba41ff0da69), UINT64_C(0xee055fe6d09373b4),
    UINT64_C(0x965bc43a32c11cdf), UINT64_C(0x803348b56c0d57dc) },
  { UINT64_C(0xb7df3d6d3be55aef), UINT64_C(0xbde5e1a374f016a8),
    UINT64_C(0xae85a291e70b8405), UINT64_C(0x3e5d36608c9de16e) },
  { UINT64_C(0xf89b212ebff2b361), UINT64_C(0xf8aea81f3bcf30e4),
    UINT64_C(0x2918600853eff177), UINT64_C(0x7bedbca33f597dfe) },
  { UINT64_C(0xfe856d095996f0ad), UINT64_C(0x64efbb39725ca360),
    UINT64_C(0x8381334dd96637e), UINT64_C(0xb262bf53d9784c66) },
  { UINT64_C(0xd6e533e9fdf20f9d), UINT64_C(0xd1d6b675a5c1ef0d),
    UINT64_C(0xf9c7cdab51bf7c7c), UINT64_C(0xb0078a4367d213e7) },
  { UINT64_C(0xf8c0e84a63da3255), UINT64_C(0x69053ca535fe7c76),
    UINT64_C(0xcde5a75b97d8f68c), UINT64_C(0xb95dd7aa3aba326f) },
  { UINT64_C(0xa677876cd91b4db7), UINT64_C(0x5175449609e74e9b),
    UINT64_C(0x14fc99261d96a986), UINT64_C(0x2a546861aa589ad3) },
  { UINT64_C(0x7ed4f97780d7d9b), UINT64_C(0xd31df71355ce0fef),
    UINT64_C(0xd03cca5725fafbe1), UINT64_C(0x4b2897419a65be3a) },
  { UINT64_C(0x90a8705f258db62f), UINT64_C(0x35af08ee282993c3),
    UINT64_C(0xae1ed53439ab9c90), UINT64_C(0xdcbe37fdc291c2fd) },
  { UINT64_C(0xa41bbb2be31b1c0d), UINT64_C(0x6081180589dd3ef8),
    UINT64_C(0x4b7dbd8430f81580), UINT64_C(0x110a608ed4e59f53) },
  { UINT64_C(0x6ec28690b038383b), UINT64_C(0x8585e5cb191ff7e5),
    UINT64_C(0x9fc3a6f5bfd3c565), UINT64_C(0x7bc836134c02a3ab) },
  { UINT64_C(0xdb860c3bb2edd691), UINT64_C(0xaf0c2c29bc774514),
    UINT64_C(0x6b9d6c44e2e4b4da), UINT64_C(0xae297947928be055) },
  { UINT64_C(0x838286838a980f9), UINT64_C(0xf67611c13023db62),
    UINT64_C(0x20d97fc73ef4300d), UINT64_C(0x750357a7a2b9a95a) },
  { UINT64_C(0x558417a74b36f77d), UINT64_C(0x607fc78172d8f97f),
    UINT64_C(0x6cd1a220df440111), UINT64_C(0x523ea6ecf83d03c3) },
  { UINT64_C(0x71779afc3646ef07), UINT64_C(0x60b572b847977bb5),
    UINT64_C(0x36a577ef7b6ba5fd), UINT64_C(0xdc551586d2e75a10) },
  { UINT64_C(0x743cda377ccb6e91), UINT64_C(0x94e67f6c2fa2698d),
    UINT64_C(0x668cc26e960fcf90), UINT64_C(0x994651c1f6e3b91) },
  { UINT64_C(0x7fdf9f3fe89153c5), UINT64_C(0x77f777bc589924eb),
    UINT64_C(0xda90a740803cbaa9), UINT64_C(0xef963da576b41c2a) },
  { UINT64_C(0xdc97d25df49b9a4b), UINT64_C(0x6498543fec190bad),
    UINT64_C(0xde85cd1728db2a19), UINT64_C(0xf4c1d5bcb645319e) },
  { UINT64_C(0x76321a778eb37d95), UINT64_C(0xbafee8a25b695bbe),
    UINT64_C(0x2ac36df2c52556ac), UINT64_C(0xc9fca6a0f9d59cd1) },
  { UINT64_C(0x7cbb5e27da3bd487), UINT64_C(0x93aa4d8b73cdc93f),
    UINT64_C(0x639679fb970c7239), UINT64_C(0x4354378afdf1def0) },
  { UINT64_C(0x9cff4ade1a009de7), UINT64_C(0xd4a80613e970f784),
    UINT64_C(0xe3fee981462cfe89), UINT64_C(0x74d15cf1990d0cda) },
  { UINT64_C(0x70eb166d05c15197), UINT64_C(0xdfc4bc34a6b9299f),
    UINT64_C(0x1ec6822735ad538f), UINT64_C(0x26250439fdbb1e5) },
  { UINT64_C(0xdcf0460b71d5fe3d), UINT64_C(0x5f59e80ae01162ae),
    UINT64_C(0x74acabfb396e5b59), UINT64_C(0xc48ca1224c9ac8e8) },
  { UINT64_C(0x5ac1ee5260b6a3c5), UINT64_C(0xc65fc19a08f67496),
    UINT64_C(0x4c58d3ade393c636), UINT64_C(0x6405a00b9caa0809) },
  { UINT64_C(0xc922dedfdd78efe1), UINT64_C(0x8d5ebaf25132993b),
    UINT64_C(0xef036a04419e9c93), UINT64_C(0x7083db9097187ecf) },
  { UINT64_C(0xe5d381dc3b8eeb9b), UINT64_C(0x2aedc76e29bfbcba),
    UINT64_C(0xf5a0b1c3d9213a49), UINT64_C(0x1b4de12afdf16be5) },
  { UINT64_C(0xd57e5347bafc6aad), UINT64_C(0xd3adcdbdf676ad53),
    UINT64_C(0xce30c88f92436dec), UINT64_C(0x435f33e513dd0ff5) },
  { UINT64_C(0x86939040983acd21), UINT64_C(0x9a210fd3891cd241),
    UINT64_C(0xfc2b231ebc7b5739), UINT64_C(0x18dff04cb2c23c4d) },
  { UINT64_C(0x395b9d69740a4ff9), UINT64_C(0x19d94e2b76559b9a),
    UINT64_C(0x7c4e6e0c7bb327d7), UINT64_C(0xfb5c579f34e707e3) },
  { UINT64_C(0x1467299c8e43d135), UINT64_C(0x5c42e47e67aaabfe),
    UINT64_C(0x9ce9543089944934), UINT64_C(0x7d7f53c436215717) },
  { UINT64_C(0x5fe440fcad975cdf), UINT64_C(0xdcf97295848ec102),
    UINT64_C(0x8772a115fc803088), UINT64_C(0xa3dd4d57f6ef905d) },
  { UINT64_C(0xcaa9a39794a6ca8d), UINT64_C(0xe24220b034512397),
    UINT64_C(0xcc20b0a1ffded263), UINT64_C(0xa74115d3d9bd0558) },
  { UINT64_C(0xf61dbd640868dea1), UINT64_C(0xfb07a70d5c13888b),
    UINT64_C(0x9ce1c48e6756983d), UINT64_C(0xea0c57196e08c7ae) },
  { UINT64_C(0xac09d98d74843be7), UINT64_C(0x6af6d47dea66c151),
    UINT64_C(0xaa6a813f1926cf91), UINT64_C(0xd9083e9308bcbc6) },
  { UINT64_C(0x2b103b9e1a6b4809), UINT64_C(0xd7733b926e821431),
    UINT64_C(0x1ae7971304d6d60c), UINT64_C(0xe4724f9a51287775) },
  { UINT64_C(0x2ab92d16960f536f), UINT64_C(0x43599acbc6a4de50),
    UINT64_C(0x4cfc834bdc1eb0dd), UINT64_C(0xd77e0b5f302a5a35) },
  { UINT64_C(0x6653323d5e3681df), UINT64_C(0xfe549db03eed11d3),
    UINT64_C(0xb3a79d7b01f2adbd), UINT64_C(0xe8fc959f6d2b6b46) },
  { UINT64_C(0xefd48c1c0624e2d7), UINT64_C(0xee017c079550828e),
    UINT64_C(0x1e196591e09877d1), UINT64_C(0x81d784deddfc4540) },
  { UINT64_C(0xa496fefe04816f0d), UINT64_C(0xc3bd3af4ef7d5c67),
    UINT64_C(0xcd0fcdaee73d6e1e), UINT64_C(0xc506538546f0628c) },
  { UINT64_C(0x1754a7b07bbdd7b1), UINT64_C(0xb74d2557e4f2aae9),
    UINT64_C(0x5f58d220838f5c12), UINT64_C(0x5f11df91d64ee8ea) },
  { UINT64_C(0x23353c829a3852cd), UINT64_C(0x4bf5b81d3217f455),
    UINT64_C(0xddce6f329a496e30), UINT64_C(0x7066fd88e79345d1) },
  { UINT64_C(0xbf831261abd59097), UINT64_C(0xcd383b8700d95aeb),
    UINT64_C(0xff6ba26d550e42f3), UINT64_C(0x249df2f0f6e87655) },
  { UINT64_C(0x57a8e656df0618e1), UINT64_C(0xf6f7de147eee7715),
    UINT64_C(0x37ed8b0bacd0cac7), UINT64_C(0x3eb1bb0cc7fda6a4) },
  { UINT64_C(0x16e9206c3100680f), UINT64_C(0x87ee64237fedc3ac),
    UINT64_C(0xf2a96fab71ebc940), UINT64_C(0x9dc79500da21fa0a) },
  { UINT64_C(0xadad4c6ee921dac7), UINT64_C(0x20dbe3352f9a4baa),
    UINT64_C(0xeb31e8af0041079), UINT64_C(0x42e407941b30f124) },
  { UINT64_C(0x635f2b3860265353), UINT64_C(0x2eb3ddf4481fe80f),
    UINT64_C(0xe2dd2a77c92e3b06), UINT64_C(0x37a7690ad2482586) },
  { UINT64_C(0xdd6d0059f44b3d09), UINT64_C(0x42fb37eb177b0e5f),
    UINT64_C(0x723c1313b4a0a2d2), UINT64_C(0x55c92a7ae27d76f0) },
  { UINT64_C(0xac4dd6b894447dd7), UINT64_C(0x12ad43de4b147c55),
    UINT64_C(0xb95cc6cf1657c330), UINT64_C(0xb871d8147aeb45e6) },
  { UINT64_C(0x42ea183eeaa87be3), UINT64_C(0xc8da795ffc813019),
    UINT64_C(0xd67992ff9bd3a566), UINT64_C(0xe2c16c398201e1d6) },
  { UINT64_C(0x15612d1550ee5b5d), UINT64_C(0xd26d1e5efbe18aec),
    UINT64_C(0x91a067ebad23de0d), UINT64_C(0x651f83bfe59e818d) },
  { UINT64_C(0x226fa19d656cb623), UINT64_C(0x1de09b73a54247a5),
    UINT64_C(0x9853e8a1198d6281), UINT64_C(0xc85af4f162905dbe) },
  { UINT64_C(0x226fa19d656cb623), UINT64_C(0x1de09b73a54247a5),
    UINT64_C(0x9853e8a1198d6281), UINT64_C(0xc85af4f162905dbe) },
  { UINT64_C(0x33dd24f9483a64a3), UINT64_C(0x7b4536c954a1420b),
    UINT64_C(0xcd957cd7930d00c3), UINT64_C(0x195df9f5f6d771d7) },
  { UINT64_C(0x282eb9ad305f6be3), UINT64_C(0x2d38340af96cd1c1),
    UINT64_C(0xefa6c4254f852b8), UINT64_C(0x7e6bc8c4c4c83cd4) },
  { UINT64_C(0xa08d0f18c5be4921), UINT64_C(0xfc6fd17f1b4effa5),
    UINT64_C(0xb5dad3e13d3a913d), UINT64_C(0x530a9801808669fd) }
};

static const u64 ODDFAC_M2[64][2] = {
  { UINT64_C(0xe1467e88bf829351), UINT64_C(0x1f3c8aeebf88861d) },
  { UINT64_C(0xb8001adb9e31b4d5), UINT64_C(0x6b5172599fcc260d) },
  { UINT64_C(0x2803ac06a0cbb91f), UINT64_C(0xac22a240d8e933e0) },
  { UINT64_C(0x1904b5d698805799), UINT64_C(0xbd9afffc28ad632b) },
  { UINT64_C(0xe12a648b5c831461), UINT64_C(0xaa72ffdd6e187c83) },
  { UINT64_C(0x3516abbd6160cfa9), UINT64_C(0x9acaf62464fb819b) },
  { UINT64_C(0xac46d25f12fe036d), UINT64_C(0x5f5593429859bb6e) },
  { UINT64_C(0x78bfa1da906b00ef), UINT64_C(0xee122482a249e96c) },
  { UINT64_C(0xf6390338b7f111bd), UINT64_C(0xab58b5b20b7c530c) },
  { UINT64_C(0xf25f80f538255d9), UINT64_C(0x89aea68d7464fae6) },
  { UINT64_C(0x4ec8ca55b8db140f), UINT64_C(0xf99b5f8cbb62390c) },
  { UINT64_C(0x4ff670740b9b30a1), UINT64_C(0x6f27c6dd34f9acc) },
  { UINT64_C(0x8fd032443a07f325), UINT64_C(0x22bc6e25208e05fd) },
  { UINT64_C(0x80dfe7965c83eeb5), UINT64_C(0xfd9ed9bf4cefe53a) },
  { UINT64_C(0xa3dc1714d1213afd), UINT64_C(0x9e70dfa3526bb65e) },
  { UINT64_C(0x205b7bbfcdc62007), UINT64_C(0x5e9881f3b8ec20af) },
  { UINT64_C(0xa78126bbe140a093), UINT64_C(0xc282a8fe2b5eae5d) },
  { UINT64_C(0x9de1dc61ca7550cf), UINT64_C(0x95621c64666fe518) },
  { UINT64_C(0x84f0046d01b492c5), UINT64_C(0x177ac4dd34cb7b22) },
  { UINT64_C(0x2d91810b945de0f3), UINT64_C(0xfab8e72cf126d8bb) },
  { UINT64_C(0xf5408b7f6008aa71), UINT64_C(0xc5f1eeee5cab500a) },
  { UINT64_C(0x43707f4863034149), UINT64_C(0xd11c10de378ed3cf) },
  { UINT64_C(0xdac65fb9679279d5), UINT64_C(0xc1eef70fc41b3b6e) },
  { UINT64_C(0xc48406e7d1114eb7), UINT64_C(0xeff1d29ab5ae2067) },
  { UINT64_C(0xa7dc9ed3c88e1271), UINT64_C(0x8eb9ebe652a4e952) },
  { UINT64_C(0xfb25b2efdb9cb30d), UINT64_C(0xd98ab2ac05e8c306) },
  { UINT64_C(0x1bebda0951c4df63), UINT64_C(0xf076cd9515bbce48) },
  { UINT64_C(0x5c85e975580ee5bd), UINT64_C(0x3c164a5310b18cc2) },
  { UINT64_C(0x1591bc60082cb137), UINT64_C(0xb442def93214a647) },
  { UINT64_C(0x2c38606318ef25d7), UINT64_C(0x4d567c6bf9d300ef) },
  { UINT64_C(0x76ca72f7c5c63e27), UINT64_C(0xcd8dd0aad1632dc7) },
  { UINT64_C(0xf04a75d17baa0915), UINT64_C(0x7dd7b20ef95ab422) },
  { UINT64_C(0x77458175139ae30d), UINT64_C(0x4a10637659db9769) },
  { UINT64_C(0xe6c1330bc1b9421), UINT64_C(0x38773db173a2bc9c) },
  { UINT64_C(0xdf87d2b5797e8293), UINT64_C(0x3fc14a5a096b9316) },
  { UINT64_C(0xefa5c703e1e68925), UINT64_C(0xa6c4ea39ca482e33) },
  { UINT64_C(0x2b6b1b3278b4f6e1), UINT64_C(0x77ffe4ef45aa58a3) },
  { UINT64_C(0xceee27b382394249), UINT64_C(0x37f4e62392de5aec) },
  { UINT64_C(0xd74e3829f5dab91d), UINT64_C(0x95b3a55d6808d306) },
  { UINT64_C(0xfdb17989c26b5f1f), UINT64_C(0x92161e0a7bb033db) },
  { UINT64_C(0xc1b7d18781530845), UINT64_C(0x68552b1b0b957833) },
  { UINT64_C(0x7b4436b2105a8561), UINT64_C(0x6c435a83eea42e09) },
  { UINT64_C(0x7ba7c0418372a7d7), UINT64_C(0x427872584545e409) },
  { UINT64_C(0x9dbc5c67feb6c639), UINT64_C(0xd2399446094de01c) },
  { UINT64_C(0x502686d7f6ff6b8f), UINT64_C(0xbf930dea412120c8) },
  { UINT64_C(0x6101855406be7a1f), UINT64_C(0x8fe92466bf9f786b) },
  { UINT64_C(0x9956afb5806930e7), UINT64_C(0xae91ae0aa81cfe8) },
  { UINT64_C(0xe1f0ee88af40f7c5), UINT64_C(0xe6b712ec9850657c) },
  { UINT64_C(0x984b057bda5c1151), UINT64_C(0x22bd24cd411b7f25) },
  { UINT64_C(0x9a49819acc13ea05), UINT64_C(0xe071d1cec1911c2e) },
  { UINT64_C(0x8ef0dead0896ef27), UINT64_C(0xba3b5aa69c717ebd) },
  { UINT64_C(0x71f7826efe292b21), UINT64_C(0x91972372b8c1ea1d) },
  { UINT64_C(0xad80a480e46986ef), UINT64_C(0x87db13b8d35cb7b9) },
  { UINT64_C(0x1cdc0ebf5e0c6f7), UINT64_C(0x368c525be6d2d6c3) },
  { UINT64_C(0x6e06f839968f68db), UINT64_C(0xff6f9fe6003d2c77) },
  { UINT64_C(0xdd5943ab56e76139), UINT64_C(0xbaa1d3821d645d61) },
  { UINT64_C(0xcdcf31bf8604c5e7), UINT64_C(0x99989cc18f274ed9) },
  { UINT64_C(0x7e2b4a847054a1cb), UINT64_C(0xff848a82e6318059) },
  { UINT64_C(0xca75697a4d3d0f5), UINT64_C(0xe19e1636a62e9606) },
  { UINT64_C(0x4703f53ac514a98b), UINT64_C(0xed6d051c711c6d00) },
  { UINT64_C(0x4703f53ac514a98b), UINT64_C(0xed6d051c711c6d00) },
  { UINT64_C(0xc8fe929d4f696f0b), UINT64_C(0xa3ef9354ff52ed23) },
  { UINT64_C(0x8a339f129c531cb), UINT64_C(0x9fd46894d40e3616) },
  { UINT64_C(0x6b86a6685fe87ae1), UINT64_C(0xc9b184288345ad46) }
};

static const u16 LOG2FAC[132] = {
  0, 0, 1, 2, 4, 6, 9, 12, 15, 18, 21, 25, 28, 32, 36, 40, 44, 48, 52, 56, 61,
  65, 69, 74, 79, 83, 88, 93, 97, 102, 107, 112, 117, 122, 127, 132, 138, 143,
  148, 153, 159, 164, 169, 175, 180, 186, 191, 197, 202, 208, 214, 219, 225,
  231, 237, 242, 248, 254, 260, 266, 272, 278, 284, 289, 295, 302, 308, 314,
  320, 326, 332, 338, 344, 350, 357, 363, 369, 375, 382, 388, 394, 401, 407,
  413, 420, 426, 433, 439, 446, 452, 458, 465, 472, 478, 485, 491, 498, 504,
  511, 518, 524, 531, 538, 544, 551, 558, 564, 571, 578, 585, 591, 598, 605,
  612, 619, 626, 632, 639, 646, 653, 660, 667, 674, 681, 688, 695, 702, 709,
  716, 723, 730, 737
};

static const u64 ODDFAC4[43][4] = {
  { UINT64_C(0x9b3093d46fdd5923), UINT64_C(0x2), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0x5e1f9767cc5866b1), UINT64_C(0x46), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x92dd23d6966aced7), UINT64_C(0x1ec), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xa30d0f4f0a196e5b), UINT64_C(0x37cc), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x8dc3e5a1977d7755), UINT64_C(0x344fd), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x2ab8ce915831734b), UINT64_C(0x655ab4), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x2ab8ce915831734b), UINT64_C(0x655ab4), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x81d2a0bc5e5fdcab), UINT64_C(0xd10b139), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x9efcac82445da75b), UINT64_C(0xde1bc4d1), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xbc8b95cf58cde171), UINT64_C(0x1e5dcbe8a8), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xa0e8444a1f3cecf9), UINT64_C(0x1114c2b2dee), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x4191deb683ce3ffd), UINT64_C(0x2780023da37d), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xddd3878bc84ebfc7), UINT64_C(0x2ee802a93224b), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xcb39a64b83ff3751), UINT64_C(0x7255867c6a398e), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xf8203f7993fc1495), UINT64_C(0x23baba06e131fc9), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xbd2a2a78b35f4bdd), UINT64_C(0x5b8e7cb1a1101758), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x84757be6b6d13921), UINT64_C(0x82b03a923651ea47), UINT64_C(0x7),
    UINT64_C(0x0) },
  { UINT64_C(0x3fbbcfc0b524988b), UINT64_C(0xf399d68f1fc25a03), UINT64_C(0x142),
    UINT64_C(0x0) },
  { UINT64_C(0xbd11ed47c8928df9), UINT64_C(0x779c38265d59de23), UINT64_C(0xde0),
    UINT64_C(0x0) },
  { UINT64_C(0x3c26b59e41c2f4c5), UINT64_C(0x675debe68cc0c48),
    UINT64_C(0x27075), UINT64_C(0x0) },
  { UINT64_C(0x677a5137e883fdb3), UINT64_C(0x9497031b6a551a7d),
    UINT64_C(0x381a83), UINT64_C(0x0) },
  { UINT64_C(0xff74e943b03b93dd), UINT64_C(0x47b99208859fdd05),
    UINT64_C(0xa4cde28), UINT64_C(0x0) },
  { UINT64_C(0xfe5ebbcb10b2bb97), UINT64_C(0xd72cb61990df9711),
    UINT64_C(0x1ee69a78), UINT64_C(0x0) },
  { UINT64_C(0xb021f1de3235e7e7), UINT64_C(0x2f8edae4bacbea71),
    UINT64_C(0x5ea239121), UINT64_C(0x0) },
  { UINT64_C(0x33509eb2e743a58f), UINT64_C(0xa4f360563de9e51a),
    UINT64_C(0x93dd792c3d), UINT64_C(0x0) },
  { UINT64_C(0x390f9da41279fb7d), UINT64_C(0xdc7c312e5598a438),
    UINT64_C(0x1d751f23d047), UINT64_C(0x0) },
  { UINT64_C(0xe5cb0154f031c559), UINT64_C(0x324e7f5a58c056da),
    UINT64_C(0x17ef294d193a6), UINT64_C(0x0) },
  { UINT64_C(0x93074695ba4ddb6d), UINT64_C(0x6a405db45fd1fb51),
    UINT64_C(0x4f4838cf639168), UINT64_C(0x0) },
  { UINT64_C(0x81c471caa636247f), UINT64_C(0x34c9e2061b25819a),
    UINT64_C(0x85c9dfddf805603), UINT64_C(0x0) },
  { UINT64_C(0xe1347289b5a1d749), UINT64_C(0x575f8f4fd50ed831),
    UINT64_C(0xcbe5f18b04927ab0), UINT64_C(0x1) },
  { UINT64_C(0x286f21c3f76ce2ff), UINT64_C(0x639ceb2ed367e95d),
    UINT64_C(0x93499acd20015ad2), UINT64_C(0xc) },
  { UINT64_C(0xbe84a2173e8ac7), UINT64_C(0x2df05d6d1222f5be),
    UINT64_C(0xcb6377ac204d38d8), UINT64_C(0x2cc) },
  { UINT64_C(0x1595065ca215b88b), UINT64_C(0x343a955b0df5d686),
    UINT64_C(0xa448e7fa8bf707d), UINT64_C(0x5133) },
  { UINT64_C(0xf95877595b018809), UINT64_C(0x9806bfc37a870e6),
    UINT64_C(0x5dccd76be41eecdb), UINT64_C(0x12b6c3) },
  { UINT64_C(0x9c2efe3c5516f887), UINT64_C(0x8e8653c742de9d88),
    UINT64_C(0x7f009f525dcfe0d5), UINT64_C(0x118b572) },
  { UINT64_C(0x373294604679382b), UINT64_C(0xf601f67aef0b898d),
    UINT64_C(0x4325f6a05a8892e2), UINT64_C(0x42e33c48) },
  { UINT64_C(0xaf1ff7a888adcd35), UINT64_C(0xca3cd8e2f265a819),
    UINT64_C(0x2198dd6af689c97b), UINT64_C(0x819844cc0) },
  { UINT64_C(0x18ddf279a2c5800b), UINT64_C(0xc4f95fd9a7045e52),
    UINT64_C(0x449e7d52abe89576), UINT64_C(0x1fe478ee348) },
  { UINT64_C(0x18ddf279a2c5800b), UINT64_C(0xc4f95fd9a7045e52),
    UINT64_C(0x449e7d52abe89576), UINT64_C(0x1fe478ee348) },
  { UINT64_C(0x505a90e2542582cb), UINT64_C(0x3515643681bf2d8),
    UINT64_C(0x6c3dd1fda60df328), UINT64_C(0x81902b47b559) },
  { UINT64_C(0x5bacad2cd8d5dc2b), UINT64_C(0x6d7c1eb06b9a4de2),
    UINT64_C(0xf3f811b267cc5828), UINT64_C(0x10b395943e6086) },
  { UINT64_C(0xfe3152bcbff89f41), UINT64_C(0xa77c082c2962623d),
    UINT64_C(0xd9eca1b12a7b1294), UINT64_C(0x45f0025cc534351) },
  { UINT64_C(0xe1467e88bf829351), UINT64_C(0x1f3c8aeebf88861d),
    UINT64_C(0x78b6bcc3d22c3bdf), UINT64_C(0x4a4f02829187786f) }
};
#endif

static const u64 DFAC[34] = {
  UINT64_C(1), UINT64_C(1), UINT64_C(2), UINT64_C(3), UINT64_C(8), UINT64_C(15),
  UINT64_C(48), UINT64_C(105), UINT64_C(384), UINT64_C(945), UINT64_C(3840),
  UINT64_C(10395), UINT64_C(46080), UINT64_C(135135), UINT64_C(645120),
  UINT64_C(2027025), UINT64_C(10321920), UINT64_C(34459425),
  UINT64_C(185794560), UINT64_C(654729075), UINT64_C(3715891200),
  UINT64_C(13749310575), UINT64_C(81749606400), UINT64_C(316234143225),
  UINT64_C(1961990553600), UINT64_C(7905853580625), UINT64_C(51011754393600),
  UINT64_C(213458046676875), UINT64_C(1428329123020800),
  UINT64_C(6190283353629375), UINT64_C(42849873690624000),
  UINT64_C(191898783962510625), UINT64_C(1371195958099968000),
  UINT64_C(6332659870762850625)
};

static const u8 per_bits[65] = {
#if LB == 64
  64, 64, 32, 21, 16, 12, 10, 9, 8, 7, 6, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 3, 2, 2,
  2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1
#else
  32, 32, 16, 10, 8, 6, 5, 4, 4, 3, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 1, 1, 1
#endif
};

static const u8 POPC7[132] = {
  0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3,
  3, 4, 3, 4, 4, 5, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5, 2, 3, 3, 4,
  3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4,
  4, 5, 2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 2, 3, 3, 4, 3, 4, 4, 5,
  3, 4, 4, 5, 4, 5, 5, 6, 3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7, 1, 2,
  2, 3
};

#define BIN2(n, k) (POPC7[k] + POPC7[(n) - (k)] - POPC7[n])

typedef struct { lp v;  sz n;  limb acc; } pack;

static INLINE void pack_add(pack * k, limb f) {
  limb h, l;
  UMUL(h, l, k->acc, f);
  if (h) { k->v[k->n++] = k->acc;  k->acc = f; }
  else k->acc = l;
}

static INLINE sz pack_end(pack * k) {
  if (k->acc != 1 || !k->n) k->v[k->n++] = k->acc;
  k->acc = 1;
  return k->n;
}

static INLINE sz mul_1_to(lp p, sz pn, limb v) {
  limb c;
  if (pn <= 4) {
    limb h, l;
    sz i;
    c = 0;
    Fi(pn, UMUL(h, l, p[i], v);  l += c;  h += l < c;  p[i] = l;  c = h);
  } else c = an_mul_1(p, p, pn, v);
  if (c) p[pn++] = c;
  return pn;
}

#define PROD_BC 24

static sz prod_limbs(lp r, clp v, sz n) {
  sz rn, h, an, bn;
  lp a, b;
  TMP_DECL;
  if (n <= PROD_BC) {
    sz i;
    r[0] = v[0];  rn = 1;
    for (i = 1; i < n; i++) {
      limb c = an_mul_1(r, r, rn, v[i]);
      if (c) r[rn++] = c;
    }
    return rn;
  }
  TMP_MARK;
  h = n / 2;
  a = TMP_LIMBS(h);  b = TMP_LIMBS(n - h);
  an = prod_limbs(a, v, h);
  bn = prod_limbs(b, v + h, n - h);
  if (an >= bn) an_mul(r, a, an, b, bn);
  else an_mul(r, b, bn, a, an);
  rn = an_norm(r, an + bn);
  TMP_FREE;
  return rn;
}

static void z_prod(az_ptr r, pack * k) {
  sz n = pack_end(k), rn;
  lp p;
  if (n == 1) { az_set_u64(r, k->v[0]);  return; }
  p = z_room(r, n);
  rn = prod_limbs(p, k->v, n);
  r->n = (ptrdiff_t) rn;
}

typedef struct { u32 * p;  sz n, cap; } primes;

#define SMALL_PRIMES_MAX 65536
static u32 small_primes_tab[6542];
static sz small_primes_n;
static int small_primes_lock;

static void small_primes_make(void) {
  static u8 comp[SMALL_PRIMES_MAX / 2];
  u32 i, j;
  sz c = 0;
  for (i = 1; (2 * i + 1) * (2 * i + 1) < SMALL_PRIMES_MAX; i++)
    if (!comp[i])
      for (j = (2 * i + 1) * (2 * i + 1) / 2; j < SMALL_PRIMES_MAX / 2; j += 2 *
           i + 1) comp[j] = 1;
  for (i = 1; i < SMALL_PRIMES_MAX / 2; i++) if (!comp[i])
    small_primes_tab[c++] = 2 * i + 1;
  __atomic_store_n(&small_primes_n, c, __ATOMIC_RELEASE);
}

static void small_primes(void) {
  if (__atomic_load_n(&small_primes_n, __ATOMIC_ACQUIRE)) return;
  while (__atomic_exchange_n(&small_primes_lock, 1, __ATOMIC_ACQUIRE)) ;
  if (!small_primes_n) small_primes_make();
  __atomic_store_n(&small_primes_lock, 0, __ATOMIC_RELEASE);
}

const u32 * z_odd_primes(sz * n) {
  small_primes();
  *n = small_primes_n;
  return small_primes_tab;
}

static sz primes_upto(const primes * ps, u64 m);

#define SIEVE_SEG 262144
static void sieve(primes * ps, u64 n) {
  u64 base = SMALL_PRIMES_MAX + 1, cnt, lo, hi, j, x, * next;
  sz c, cap, np, ns, i, w, wn, bytes, f;
  const u32 * tp;
  limb b, m, * seg, mk[512];
  u32 off[32], ph[32], st[32];
  ps->p = NULL;  ps->n = 0;  ps->cap = 0;
  if (n < 3) return;
  small_primes();
  tp = small_primes_tab;
  if (n <= SMALL_PRIMES_MAX) {
    ps->p = small_primes_tab;  ps->n = small_primes_n;
    ps->n = primes_upto(ps, n);
    return;
  }
  cap = (sz) (n * 29 / (16 * (u64) arb_ilog2(n)) + 16);
  ps->p = (u32 *) arb_alloc(cap * sizeof (u32));
  memcpy(ps->p, tp, (size_t) small_primes_n * sizeof (u32));
  c = small_primes_n;
  for (np = 0; np < small_primes_n && (u64) tp[np] * tp[np] <= n; np++) ;
  cnt = (n - base) / 2 + 1;
  bytes = SIEVE_SEG / 8 + np * (sz) sizeof (u64);
  next = (u64 *) arb_alloc(bytes);
  seg = (limb *) (next + np);
  Fi(np,
    x = (base + tp[i] - 1) / tp[i] * tp[i];  if (!(x & 1)) x += tp[i];
    next[i] = (x - base) / 2);
  for (ns = 0, f = 0; tp[ns] < LB; f += tp[ns], ns++) {
    u32 p = tp[ns], g;
    off[ns] = (u32) f;  st[ns] = LB % p;
    ph[ns] = (u32) ((p - next[ns] % p) % p);
    for (g = 0; g < p; g++) {
      u32 t;
      for (m = 0, t = (p - g) % p; t < LB; t += p) m |= (limb) 1 << t;
      mk[f + g] = m;
    }
  }
  for (lo = 0; lo < cnt; lo = hi) {
    hi = MIN(lo + SIEVE_SEG, cnt);
    wn = (sz) ((hi - lo + LB - 1) / LB);
    for (w = 0; w < wn; w++) {
      for (m = 0, i = 0; i < ns; i++) {
        u32 g = ph[i];
        m |= mk[off[i] + g];
        g += st[i];  ph[i] = g >= tp[i] ? g - tp[i] : g;
      }
      seg[w] = m;
    }
    for (i = ns; i < np; i++) {
      u64 p = tp[i];
      for (j = next[i] - lo; j < hi - lo; j += p) seg[j / LB] |= (limb)
        1 << (j % LB);
      next[i] = j + lo;
    }
    if ((hi - lo) % LB) seg[wn - 1] |= LMAX << ((hi - lo) % LB);
    for (w = 0; w < wn; w++)
      for (b = ~seg[w]; b; b &= b - 1) ps->p[c++] = (u32)
        (base + 2 * (lo + (u64) w * LB + (u64) arb_ctz(b)));
  }
  arb_free(next, bytes);
  ps->n = c;  ps->cap = cap;
}

static void primes_free(primes * ps) {
  if (ps->cap) arb_free(ps->p, ps->cap * sizeof (u32));
}

static sz primes_upto(const primes * ps, u64 m) {
  sz lo = 0, hi = ps->n;
  while (lo < hi) {
    sz mid = (lo + hi) / 2;  if (ps->p[mid] <= m) lo = mid + 1;  else hi = mid;
  }
  return lo;
}

#define SWING_RUNS 8

static void swing_pack(pack * k, const primes * ps, u64 n) {
  const u32 * pp = ps->p;
  sz i = primes_upto(ps, n), lo;
  u64 q, b;
  int cnt = 0, per = 0, j;
  limb acc = 1;
  for (q = 1; q <= SWING_RUNS; q++) {
    b = n / (q + 1);
    if (b * b < n) break;
    lo = primes_upto(ps, b);
    if (q & 1)
      while (i > lo) {
        per = per_bits[arb_ilog2(pp[i - 1]) + 1];
        acc = 1;
        if (i - lo >= (sz) per) {
          for (j = 0; j < per; j++) acc *= pp[i - 1 - j];
          k->v[k->n++] = acc;  i -= per;
        } else {
          while (i > lo) acc *= pp[--i];
          pack_add(k, acc);
        }
      }
    i = lo;
  }
  acc = 1;  q = 0;
  for (; i > 0; i--) {
    u64 p = pp[i - 1];
    if (p * p <= n) break;
    if (!q) q = n / p;
    while ((q + 1) * p <= n) q++;
    if (!(q & 1)) continue;
    if (!cnt) per = per_bits[arb_ilog2(p) + 1];
    acc *= p;
    if (++cnt == per) { k->v[k->n++] = acc;  acc = 1;  cnt = 0; }
  }
  if (cnt) k->v[k->n++] = acc;
  for (; i > 0; i--) {
    u64 p = pp[i - 1], t = n, pe = 1;
    while ((t /= p)) if (t & 1) pe *= p;
    if (pe > 1) pack_add(k, (limb) pe);
  }
}

static sz fac_limbs(u64 n) {
  return (sz) (n / LB * (u64) (arb_ilog2(n) + 1) + (n % LB) *
               (u64) (arb_ilog2(n) + 1) / LB + 2);
}

#define FAC_DIRECT 384

static INLINE limb O3f(limb x) { limb y = x + 2;  return y * (y * y - 4); }
static INLINE limb O4f(limb x) { limb a = x * (x + 6);  return a * (a + 8); }
static INLINE limb O6f(limb x) {
  limb a = x * (x + 10);  return a * (a + 16) * (a + 24);
}

static INLINE limb O8f(limb x) {
  limb a = x * (x + 14), b = a * (a + 48);  return b * (b + 16 * a + 960);
}

static INLINE limb odd_run(limb x, int c) {
  switch (c) {
  case 1: return x;
  case 2: return x * (x + 2);
  case 3: return O3f(x);
  case 4: return O4f(x);
  case 5: return O4f(x) * (x + 8);
  case 6: return O6f(x);
  case 7: return O6f(x) * (x + 12);
  case 8: return O8f(x);
  case 9: return O8f(x) * (x + 16);
  case 10: return O8f(x) * ((x + 16) * (x + 18));
  case 11: return O8f(x) * O3f(x + 16);
  default: return O6f(x) * O6f(x + 12);
  }
}

static sz odd_runs(lp v, sz vn, u64 lo, u64 hi) {
  int per = MIN(per_bits[arb_ilog2(hi | 1) + 1], 12);
  u64 x = lo, step = 2 * (u64) per;
  for (; x + step - 2 <= hi; x += step) v[vn++] = odd_run(x, per);
  if (x <= hi) v[vn++] = odd_run(x, (int) ((hi - x) / 2 + 1));
  return vn;
}

static void oddfac_direct(az_ptr r, u64 n, u64 s) {
  limb v[FAC_DIRECT / 2 + 32];
  sz vn = 0, rn, sl = (sz) (s / LB), i;
  unsigned sb = (unsigned) (s % LB);
  lp p;
#if LB == 64
  while (n > 68) {
    v[vn++] = DFAC[33];
    vn = odd_runs(v, vn, 35, n - !(n & 1));
    n /= 2;
  }
  p = z_room(r, vn + sl + 5);
  p += sl;
  if (n <= 25) { p[0] = ODDFAC[n];  rn = 1; }
  else { an_copy(p, ODDFAC4[n - 26], 4);  rn = 4 - !p[3] - (!p[3] && !p[2]); }
#else
  for (; n > 2; n /= 2) vn = odd_runs(v, vn, 3, n - !(n & 1));
  p = z_room(r, vn + sl + 3);
  p += sl;
  p[0] = 1;  rn = 1;
#endif
  if (vn <= PROD_BC) { Fi(vn, rn = mul_1_to(p, rn, v[i])); }
  else {
    lp t;
    sz tn;
    TMP_DECL;
    TMP_MARK;
    t = TMP_LIMBS(vn + 2);
    tn = prod_limbs(t, v, vn);
    an_copy(t + tn, p, rn);
    an_mul(p, t, tn, t + tn, rn);
    rn = an_norm(p, tn + rn);
    TMP_FREE;
  }
  if (sb) {
    limb c = p[rn - 1] >> (LB - sb);
    if (rn <= 4) {
      for (i = rn - 1; i > 0; i--)
        p[i] = (p[i] << sb) | (p[i - 1] >> (LB - sb));
      p[0] <<= sb;
    } else an_lshift(p, p, rn, sb);
    if (c) p[rn++] = c;
  }
  an_zero(p - sl, sl);
  r->n = (ptrdiff_t) (rn + sl);
}

static void oddfac(az_ptr r, u64 n, const primes * ps) {
  u64 ns[64];
  int m = 0;
  sz room, rn, sn;
  lp x, y, sw;
  pack k;
  TMP_DECL;
  while (n > FAC_DIRECT) { ns[m++] = n;  n /= 2; }
  oddfac_direct(r, n, 0);
  if (!m) return;
  room = fac_limbs(ns[0]);
  TMP_MARK;
  x = TMP_LIMBS(room);
  sw = TMP_LIMBS(room);
  y = z_need(r, room);
  k.v = TMP_LIMBS(primes_upto(ps, ns[0]) + 2);
  k.n = 0;  k.acc = 1;
  rn = ZN(r);
  while (m--) {
    sz kn;
    an_sqr(x, y, rn);
    rn = an_norm(x, 2 * rn);
    swing_pack(&k, ps, ns[m]);
    kn = pack_end(&k);
    sn = prod_limbs(sw, k.v, kn);
    k.n = 0;
    if (rn >= sn) an_mul(y, x, rn, sw, sn);
    else an_mul(y, sw, sn, x, rn);
    rn = an_norm(y, rn + sn);
  }
  r->n = (ptrdiff_t) rn;
  TMP_FREE;
}

void az_fac_u64(az_ptr r, u64 n) {
  primes ps;
  if (n <= 20) { az_set_u64(r, FAC[n]);  return; }
  if (n <= FAC_DIRECT) {
    oddfac_direct(r, n, n - (u64) arb_popc64(n));  return;
  }
  sieve(&ps, n);
  oddfac(r, n, &ps);
  primes_free(&ps);
  az_mul_2exp(r, r, n - (u64) arb_popc64(n));
}

#define DFAC_DIRECT 1024

#if LB == 64
static const u64 DFAC4[32][4] = {
  { UINT64_C(0x3ea750546adb3e3), UINT64_C(0xc), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0x90e2e9c3371affcf), UINT64_C(0x1bc), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x12919cbd651cf889), UINT64_C(0x43ba), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xf9521a5531a3cdf1), UINT64_C(0xad8cc), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xe0ca6c4f5683977b), UINT64_C(0x1d26a6d), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x839509f23521a09f), UINT64_C(0x51fcb550), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x285cd377c12c7d31), UINT64_C(0xf0d6549c8), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xb9c479ebf983f661), UINT64_C(0x2e190631f4f), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x2244a02b54a1553), UINT64_C(0x92efc3bf3ce2), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x7183528f88566a2f), UINT64_C(0x1e6ba386979aca), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x6336bcd64a90d019), UINT64_C(0x6892021ea92417e), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x17300bb69a3e5591), UINT64_C(0x7488278d3a909524), UINT64_C(0x1),
    UINT64_C(0x0) },
  { UINT64_C(0x5812b3158c5db86b), UINT64_C(0xdb611d8c7f525f51), UINT64_C(0x55),
    UINT64_C(0x0) },
  { UINT64_C(0xfc74ac227254f17f), UINT64_C(0x46240a7a56a0b661),
    UINT64_C(0x1475), UINT64_C(0x0) },
  { UINT64_C(0x20b65c7a22e76e41), UINT64_C(0x42de941b518ce21d),
    UINT64_C(0x508dc), UINT64_C(0x0) },
  { UINT64_C(0x4e4d7b02dcc2fe81), UINT64_C(0xfa839aefb4c56965),
    UINT64_C(0x1473fec), UINT64_C(0x0) },
  { UINT64_C(0x7e4731bfc7089bc3), UINT64_C(0x90718cbc4faa9583),
    UINT64_C(0x55a5bb05), UINT64_C(0x0) },
  { UINT64_C(0x93068b0a551fb8f), UINT64_C(0xee9aeec178fa4c71),
    UINT64_C(0x1715ab687f), UINT64_C(0x0) },
  { UINT64_C(0x8c6d08fdd9bcc4a9), UINT64_C(0x2cf837a88d6b3359),
    UINT64_C(0x6670289fb7b), UINT64_C(0x0) },
  { UINT64_C(0xb17906316d41431), UINT64_C(0xd2c7df105391a489),
    UINT64_C(0x1d35fb958b61f), UINT64_C(0x0) },
  { UINT64_C(0x3fe74d07b021ea5b), UINT64_C(0xc08e59c87bab3426),
    UINT64_C(0x88ed0b4cfd5b52), UINT64_C(0x0) },
  { UINT64_C(0x38922b4ffa337d5f), UINT64_C(0xead1014d327eaf81),
    UINT64_C(0x292f4c66283477e3), UINT64_C(0x0) },
  { UINT64_C(0x751b5dae35e3b051), UINT64_C(0x767f66d2951828e0),
    UINT64_C(0xb59893866830ff55), UINT64_C(0xc) },
  { UINT64_C(0xda8a41f0d0ac9a1), UINT64_C(0x7e4f88a12ca4ef05),
    UINT64_C(0x7546ad86f780ca0a), UINT64_C(0x405) },
  { UINT64_C(0x6dad36113a7f5f33), UINT64_C(0xf3c94c4179797ea3),
    UINT64_C(0x5ea42c23ec18166), UINT64_C(0x14dc5) },
  { UINT64_C(0x6a82f3b86c4a9bef), UINT64_C(0xf1d651bd55570c43),
    UINT64_C(0xf6c82a7ed63ff72e), UINT64_C(0x6ed26a) },
  { UINT64_C(0x3280d3accd5afe39), UINT64_C(0x2fd5c75800952ae9),
    UINT64_C(0xde06711acfbd00f4), UINT64_C(0x25a98259) },
  { UINT64_C(0x8ec9971364a261d1), UINT64_C(0xa1524d9833dbeb12),
    UINT64_C(0x303d525238b554e4), UINT64_C(0xd17ee513e) },
  { UINT64_C(0xc1a8b3e4c5b8c54b), UINT64_C(0x5841951a6f2c8f98),
    UINT64_C(0x25cc433a28752d45), UINT64_C(0x4a781b6e11b) },
  { UINT64_C(0x5a495a1bd41fac3f), UINT64_C(0xfd32a9a63302a7e),
    UINT64_C(0xbb346c20b2917231), UINT64_C(0x1b0da1f6fc6dc) },
  { UINT64_C(0x81387053b7c0eb61), UINT64_C(0xdf5ccf4acedfc4e3),
    UINT64_C(0x7874202243f96034), UINT64_C(0xa0a0f1aa7acbe9) },
  { UINT64_C(0xf6628fb8a0192fc1), UINT64_C(0xa22a8b5862c99a33),
    UINT64_C(0xa4002cfbc17d7408), UINT64_C(0x3cdcfb9198874376) }
};
#endif

static void dfac_direct(az_ptr r, u64 n) {
  lp v, p;
  sz vn;
  TMP_DECL;
#if LB == 64
  if (n <= 97) {
    p = z_room(r, 4);
    an_copy(p, DFAC4[(n - 35) / 2], 4);
    r->n = 4 - !p[3] - (!p[3] && !p[2]);
    return;
  }
#endif
  TMP_MARK;
  v = TMP_LIMBS(n / 2 + 2);
#if LB == 64
  v[0] = DFAC[33];
  vn = odd_runs(v, 1, 35, n);
#else
  vn = odd_runs(v, 0, 3, n);
#endif
  p = z_room(r, vn);
  r->n = (ptrdiff_t) prod_limbs(p, v, vn);
  TMP_FREE;
}

static NOINLINE void dfac_big(az_ptr r, u64 n) {
  primes ps;
  az_t s;
  pack k;
  TMP_DECL;
  if (!(n & 1)) {
    u64 h = n / 2;
    if (h > 20 && h <= FAC_DIRECT)
      oddfac_direct(r, h, 2 * h - (u64) arb_popc64(h));
    else { az_fac_u64(r, h);  az_mul_2exp(r, r, h); }
    return;
  }
  if (n <= DFAC_DIRECT) { dfac_direct(r, n);  return; }
  sieve(&ps, n);
  oddfac(r, n / 2, &ps);
  TMP_MARK;
  k.v = TMP_LIMBS(ps.n + 2);  k.n = 0;  k.acc = 1;
  swing_pack(&k, &ps, n);
  az_init(s);
  z_prod(s, &k);
  az_mul(r, r, s);
  az_clear(s);
  TMP_FREE;
  primes_free(&ps);
}

void az_2fac_u64(az_ptr r, u64 n) {
  if (n <= 33) {
#if LB == 64
    z_need(r, 1)[0] = DFAC[n];  r->n = 1;
#else
    az_set_u64(r, DFAC[n]);
#endif
    return;
  }
#if LB == 64
  if (!(n & 1) && n <= 136) {
    u64 h = n / 2;
    unsigned s = (unsigned) (n - (u64) arb_popc64(h)), sb = s % LB;
    sz sl = (sz) (s / LB), rn = sl + 5;
    limb a0, a1, a2, a3;
    lp p = z_room(r, 7);
    if (h <= 25) { a0 = ODDFAC[h];  a1 = a2 = a3 = 0; }
    else {
      const u64 * t = ODDFAC4[h - 26];  a0 = t[0];  a1 = t[1];  a2 = t[2];
      a3 = t[3];
    }
    p[0] = p[1] = 0;
    p[sl] = a0 << sb;
    p[sl + 1] = a1 << sb | a0 >> 1 >> (LB - 1 - sb);
    p[sl + 2] = a2 << sb | a1 >> 1 >> (LB - 1 - sb);
    p[sl + 3] = a3 << sb | a2 >> 1 >> (LB - 1 - sb);
    p[sl + 4] = a3 >> 1 >> (LB - 1 - sb);
    while (!p[rn - 1]) rn--;
    r->n = (ptrdiff_t) rn;
    return;
  }
#endif
  dfac_big(r, n);
}

static u64 gcd64(u64 a, u64 b) {
  unsigned s = 0;
  while (!((a | b) & 1)) { a >>= 1;  b >>= 1;  s++; }
  while (!(a & 1)) a >>= 1;
  while (!(b & 1)) b >>= 1;
#if LB == 64
  return (u64) an_gcd_11(a, b) << s;
#else
  while (a != b) {
    if (a < b) { u64 t = a;  a = b;  b = t; }
    a -= b;
    while (!(a & 1)) a >>= 1;
  }
  return a << s;
#endif
}

void az_mfac_u64(az_ptr r, u64 n, u64 m) {
  pack k;
  u64 x, cnt;
  sz cap;
  TMP_DECL;
  if (!n) { az_set_u64(r, 1);  return; }
  if (!m) { az_set_u64(r, n);  return; }
  if (m == 1) { az_fac_u64(r, n);  return; }
  if (m == 2) { az_2fac_u64(r, n);  return; }
  if (n <= m) { az_set_u64(r, n);  return; }
#if LB == 64
  { limb a = n, h, l;
    for (x = n - m; ; x -= m) {
      UMUL(h, l, a, x);
      if (h) break;
      a = l;
      if (x <= m) {
        z_need(r, 1)[0] = a;  r->n = 1;
        return;
      }
    }
  }
#endif
  cnt = (n - 1) / m + 1;
  { u64 g = gcd64(n, m);
    if (g > 1) {
      az_t t;
      az_init(t);
      az_u64_pow_u64(t, g, cnt);
      az_mfac_u64(r, n / g, m / g);
      az_mul(r, r, t);
      az_clear(t);
      return;
    }
  }
  cap = (sz) cnt + 1;
  TMP_MARK;
  k.v = TMP_LIMBS(cap);  k.n = 0;  k.acc = 1;
  for (x = n; ; x -= m) {
    if (LB == 64 || x <= LMAX) pack_add(&k, (limb) x);
    if (x <= m) break;
  }
  z_prod(r, &k);
  TMP_FREE;
  for (x = n; LB < 64 && x > LMAX; x -= m) {
    az_mul_u64(r, r, x);  if (x <= m) break;
  }
}

static const u64 PRIMORIAL[53] = {
  UINT64_C(1), UINT64_C(1), UINT64_C(2), UINT64_C(6), UINT64_C(6), UINT64_C(30),
  UINT64_C(30), UINT64_C(210), UINT64_C(210), UINT64_C(210), UINT64_C(210),
  UINT64_C(2310), UINT64_C(2310), UINT64_C(30030), UINT64_C(30030),
  UINT64_C(30030), UINT64_C(30030), UINT64_C(510510), UINT64_C(510510),
  UINT64_C(9699690), UINT64_C(9699690), UINT64_C(9699690), UINT64_C(9699690),
  UINT64_C(223092870), UINT64_C(223092870), UINT64_C(223092870),
  UINT64_C(223092870), UINT64_C(223092870), UINT64_C(223092870),
  UINT64_C(6469693230), UINT64_C(6469693230), UINT64_C(200560490130),
  UINT64_C(200560490130), UINT64_C(200560490130), UINT64_C(200560490130),
  UINT64_C(200560490130), UINT64_C(200560490130), UINT64_C(7420738134810),
  UINT64_C(7420738134810), UINT64_C(7420738134810), UINT64_C(7420738134810),
  UINT64_C(304250263527210), UINT64_C(304250263527210),
  UINT64_C(13082761331670030), UINT64_C(13082761331670030),
  UINT64_C(13082761331670030), UINT64_C(13082761331670030),
  UINT64_C(614889782588491410), UINT64_C(614889782588491410),
  UINT64_C(614889782588491410), UINT64_C(614889782588491410),
  UINT64_C(614889782588491410), UINT64_C(614889782588491410)
};

void az_primorial_u64(az_ptr r, u64 n) {
  primes ps;
  pack k;
  sz i;
  TMP_DECL;
  if (n <= 52) { az_set_u64(r, PRIMORIAL[n]);  return; }
  sieve(&ps, n);
  TMP_MARK;
  k.v = TMP_LIMBS(ps.n + 2);  k.n = 0;  k.acc = 2;
  Fi(ps.n, pack_add(&k, ps.p[i]));
  z_prod(r, &k);
  TMP_FREE;
  primes_free(&ps);
}

#define BIN_SMALLK 67

static INLINE limb P3f(limb x) { limb y = x + 1;  return y * (y * y - 1); }
static INLINE limb P4f(limb x) { limb a = x * (x + 3);  return a * (a + 2); }
static INLINE limb P6f(limb x) {
  limb a = x * (x + 5);  return a * (a + 4) * (a + 6);
}

static INLINE limb P8f(limb x) {
  limb a = x * (x + 7), b = a * (a + 12);  return b * (b + 4 * a + 60);
}
#define P1(x) (x)
#define P2(x) ((x) * ((x) + 1))
#define P3(x) P3f(x)
#define P4(x) P4f(x)
#define P5(x) (P4f(x) * ((x) + 4))
#define P6(x) P6f(x)
#define P7(x) (P6f(x) * ((x) + 6))
#define P8(x) P8f(x)

static INLINE limb prod_run(limb x, int c) {
  switch (c) {
  case 1: return x;
  case 2: return P2(x);
  case 3: return P3(x);
  case 4: return P4(x);
  case 5: return P5(x);
  case 6: return P6(x);
  case 7: return P7(x);
  case 8: return P8(x);
  case 9: return P4(x) * P5(x + 4);
  case 10: return P5(x) * P5(x + 5);
  case 11: return P5(x) * P6(x + 5);
  case 12: return P6(x) * P6(x + 6);
  case 13: return P6(x) * P7(x + 6);
  case 14: return P7(x) * P7(x + 7);
  case 15: return P7(x) * P8(x + 7);
  default: return P8(x) * P8(x + 8);
  }
}

#if LB == 64
static NOINLINE limb prod_run_o(limb x, int c) { return prod_run(x, c); }

#if ARB_X64 && LB == 64
#define UMULR(hi, lo, a, b) do { limb umulr_l_; \
  __asm__("mulq %3" : "=a" (umulr_l_), "=d" (hi) \
          : "%0" ((limb) (a)), "rm" ((limb) (b)) : "cc"); \
  (lo) = umulr_l_; } while (0)
#else
#define UMULR UMUL
#endif

#define RUN(x, c) \
  ((c) == 1 ? (limb) (x) : (c) == 2 ? (limb) (x) * ((x) + 1) : \
   prod_run_o((x), (c)))

#if ARB_DLIMB && LB == 64
static INLINE sz bdiv3(lp q, limb A0, limb A1, limb A2, limb d, limb di) {
  limb t, x1, x2, u;
  dlimb p0, p1, p2, e, w;
  sz m = 3;
  t = (limb) ((dlimb) d * di >> LB);
  x1 = -t * di;
  e = (dlimb) d * x1;
  u = (limb) (e >> LB) + ((t | (limb) e) != 0);
  x2 = -u * di;
  p0 = (dlimb) A0 * di;  p1 = (dlimb) A0 * x1;  p2 = (dlimb) A1 * di;
  w = (p0 >> LB) + (limb) p1 + (limb) p2;
  q[0] = (limb) p0;  q[1] = (limb) w;
  q[2] = (limb) (w >> LB) + (limb) (p1 >> LB) + (limb) (p2 >> LB) + A0 * x2 +
      A1 * x1 + A2 * di;
  while (m && !q[m - 1]) m--;
  return m;
}
#endif

static sz bdiv_q_1_pi(lp q, clp a, sz n, limb d, limb di, unsigned s) {
  limb c = 0, h, l, x;
  sz i, m = n;
  if (s && n > 1 && !(a[n - 1] >> s)) m--;
#if ARB_DLIMB && LB == 64
  if (m <= 3) {
    limb A0, A1 = 0, A2 = 0;
    A0 = s ? (a[0] >> s) | (n > 1 ? a[1] << (LB - s) : 0) : a[0];
    if (m > 1) A1 = s ? (a[1] >> s) | (n > 2 ? a[2] << (LB - s) : 0) : a[1];
    if (m > 2) A2 = s ? (a[2] >> s) | (n > 3 ? a[3] << (LB - s) : 0) : a[2];
    return bdiv3(q, A0, A1, A2, d, di);
  }
#endif
  if (s) {
    for (i = 0; i + 1 < m; i++) {
      x = (a[i] >> s) | (a[i + 1] << (LB - s));
      l = x - c;  c = l > x;
      l *= di;
      q[i] = l;
      UMUL(h, x, l, d);
      c += h;
    }
    x = m < n ? (a[i] >> s) | (a[i + 1] << (LB - s)) : a[i] >> s;
    q[i] = (x - c) * di;
  } else {
    for (i = 0; i + 1 < m; i++) {
      x = a[i];
      l = x - c;  c = l > x;
      l *= di;
      q[i] = l;
      UMUL(h, x, l, d);
      c += h;
    }
    q[i] = (a[i] - c) * di;
  }
  while (m && !q[m - 1]) m--;
  return m;
}

static INLINE sz bin_inv(lp p, u64 n, u64 k) {
  u64 x = n - k + 1, left = k;
  int per = MIN(per_bits[arb_ilog2(n) + 1], 16), c;
  unsigned s = (unsigned) (k - POPC7[k]);
  limb r[132], w[BIN_W + 3], A[BIN_W], h, l, cy, c0, c1, c2;
  const limb * X = ODDFAC_INVW[k];
  sz m, wn, j = 0, i, t, sq = (sz) ((s - 1) / LB);
  u64 bits = 0;
  if (k * (u64) (arb_ilog2(n) + 1) > LB * BIN_W + LOG2FAC[k] + k) return 0;
  do {
    c = (int) MIN((u64) per, left);
    r[j] = prod_run_o(x, c);
    bits += (u64) (LB - arb_clz(r[j]));
    j++;  x += (u64) c;  left -= (u64) c;
  } while (left);
  bits -= LOG2FAC[k];
  m = (sz) ((bits + LB - 1) / LB);
  if (m > BIN_W) return 0;
  w[0] = r[0];  wn = 1;
  if (!sq) {
    for (i = 1; i < j; i++) {
      cy = 0;
      for (t = 0; t < wn; t++) {
        UMULR(h, l, w[t], r[i]);  l += cy;  h += l < cy;  w[t] = l;  cy = h;
      }
      if (wn <= m) w[wn++] = cy;
    }
    for (t = 0; t < m; t++) {
      limb lo = t < wn ? w[t] : 0, hi = t + 1 < wn ? w[t + 1] : 0;
      A[t] = s == LB ? hi : (lo >> s) | (hi << (LB - s));
    }
  } else {
    for (i = 1; i < j; i++) {
      cy = 0;
      for (t = 0; t < wn; t++) {
        UMULR(h, l, w[t], r[i]);  l += cy;  h += l < cy;  w[t] = l;  cy = h;
      }
      if (wn <= m + sq) w[wn++] = cy;
    }
    s -= (unsigned) sq * LB;
    for (t = 0; t < m; t++) {
      limb lo = t + sq < wn ? w[t + sq] : 0,
     hi = t + sq + 1 < wn ? w[t + sq + 1] : 0;
      A[t] = s == LB ? hi : (lo >> s) | (hi << (LB - s));
    }
  }
  c0 = c1 = c2 = 0;
  for (t = 0; t < m; t++) {
    for (i = 0; i <= t; i++) {
      UMULR(h, l, A[i], X[t - i]);
      c0 += l;  cy = c0 < l;
      c1 += h;  c2 += c1 < h;
      c1 += cy;  c2 += c1 < cy;
    }
    p[t] = c0;  c0 = c1;  c1 = c2;  c2 = 0;
  }
  while (m && !p[m - 1]) m--;
  return m;
}

static NOINLINE sz bin_inv_o(lp p, u64 n, u64 k) { return bin_inv(p, n, k); }

static sz bin_room(u64 n, u64 k) {
  return (sz) (k * (u64) (arb_ilog2(n) + 1) / LB + 3);
}

static INLINE sz bin_two(lp p, u64 n, u64 k) {
  const u64 * a = ODDFAC_M2[n - 68], * b = ODDFAC_INVW[k],
            * c = ODDFAC_INVW[n - k];
  limb h, l, h2, l2;
  unsigned e = (unsigned) BIN2(n, k);
  UMUL(h, l, a[0], b[0]);
  h += a[0] * b[1] + a[1] * b[0];
  UMUL(h2, l2, l, c[0]);
  h2 += l * c[1] + h * c[0];
  h2 = h2 << e | l2 >> 1 >> (63 - e);  l2 <<= e;
  p[0] = l2;  p[1] = h2;
  return h2 ? 2 : 1;
}

static sz bin_limbs(lp p, u64 n, u64 k) {
  u64 x = n - k + 1, left = k;
  int per, c;
  sz rn;
  if (n <= 67) {
    p[0] = (ODDFAC[n] * ODDFAC_INV[k] * ODDFAC_INV[n - k]) << BIN2(n, k);
    return 1;
  }
  per = MIN(per_bits[arb_ilog2(n) + 1], 16);
  if (n <= 131 && k > (u64) per) return bin_two(p, n, k);
  if ((u64) per >= k)
    return p[0] = (prod_run_o(x, (int) k) >> (k - POPC7[k])) * ODDFAC_INV[k],
           1;
  if (4 * (u64) per >= k) {
    int c2 = (int) MIN((u64) per, k - (u64) per), c3, c4;
    unsigned sh = (unsigned) (k - POPC7[k]);
    const limb * X = ODDFAC_INVW[k];
    limb r1 = prod_run_o(x, per), r2 = RUN(x + (u64) per, c2), r3, r4;
    limb h, l, w0, w1, w2, w3, a0, a1, a2, a3, c0, cc1, cc2, cy;
    UMULR(h, l, r1, r2);
    if ((u64) (per + c2) == k) {
      a0 = (l >> sh) | (h << (LB - sh));  a1 = h >> sh;
      UMULR(c0, p[0], a0, X[0]);
      p[1] = cc1 = c0 + a0 * X[1] + a1 * X[0];
      return cc1 ? 2 : 1;
    }
    c3 = (int) MIN((u64) per, k - (u64) (per + c2));
    c4 = (int) k - per - c2 - c3;
    r3 = RUN(x + (u64) (per + c2), c3);
    { limb h0, l1, h1;
      if (c4) {
        limb g, m0, m1, t0, t1, t2, u0;
        r4 = RUN(x + (u64) (per + c2 + c3), c4);
        UMULR(g, m0, r3, r4);
        UMULR(h0, w0, l, m0);  UMULR(h1, l1, h, m0);
        UMULR(t0, u0, l, g);  UMULR(t1, m1, h, g);
        w1 = h0 + l1;  cy = w1 < h0;
        w1 += u0;  cy += w1 < u0;
        w2 = h1 + t0;  t2 = w2 < t0;
        w2 += m1;  t2 += w2 < m1;
        w2 += cy;  t2 += w2 < cy;
        w3 = t1 + t2;
      } else {
        UMULR(h0, w0, l, r3);  UMULR(h1, l1, h, r3);
        w1 = h0 + l1;  w2 = h1 + (w1 < h0);  w3 = 0;
      }
    }
    a0 = (w0 >> sh) | (w1 << (LB - sh));  a1 = (w1 >> sh) | (w2 << (LB - sh));
    a2 = (w2 >> sh) | (w3 << (LB - sh));  a3 = w3 >> sh;
#define ACC3(u, v) do { UMULR(h, l, u, v);  c0 += l;  cy = c0 < l; \
  cc1 += h;  cc2 += cc1 < h;  cc1 += cy;  cc2 += cc1 < cy; } while (0)
    c0 = cc1 = cc2 = 0;
    ACC3(a0, X[0]);  p[0] = c0;  c0 = cc1;  cc1 = cc2;  cc2 = 0;
    ACC3(a0, X[1]);  ACC3(a1, X[0]);  p[1] = c0;  c0 = cc1;  cc1 = cc2;
    cc2 = 0;
    if (!c4) {
      p[2] = c0 + a0 * X[2] + a1 * X[1] + a2 * X[0];
      return p[2] ? 3 : p[1] ? 2 : 1;
    }
    ACC3(a0, X[2]);  ACC3(a1, X[1]);  ACC3(a2, X[0]);  p[2] = c0;  c0 = cc1;
    p[3] = c0 + a0 * X[3] + a1 * X[2] + a2 * X[1] + a3 * X[0];
#undef ACC3
    return p[3] ? 4 : p[2] ? 3 : p[1] ? 2 : 1;
  }
  if (k > 25 && (rn = bin_inv(p, n, k))) return rn;
  if (k <= 25) {
    c = (int) MIN((u64) per, left);
    p[0] = prod_run_o(x, c);  rn = 1;
    x += (u64) c;  left -= (u64) c;
    while (left) {
      c = (int) MIN((u64) per, left);
      rn = mul_1_to(p, rn, prod_run_o(x, c));
      x += (u64) c;  left -= (u64) c;
    }
    return bdiv_q_1_pi(p, p, rn, ODDFAC[k], ODDFAC_INV[k],
                       (unsigned) (k - POPC7[k]));
  }
  { u64 h = k / 2, k2 = k - h, n2 = n - h;
    if (n2 <= 67) {
      rn = bin_limbs(p, n, h);
      rn = mul_1_to(p, rn,
                    (ODDFAC[n2] * ODDFAC_INV[k2] * ODDFAC_INV[n2 - k2]) <<
                        BIN2(n2, k2));
    } else {
      limb a[BIN_SMALLK / 2 + 4], b[BIN_SMALLK / 2 + 4];
      sz an = bin_limbs(a, n, h), bn = bin_limbs(b, n2, k2);
      if (an >= bn) an_mul(p, a, an, b, bn);
      else an_mul(p, b, bn, a, an);
      rn = an + bn;
      rn -= !p[rn - 1];
    }
    return bdiv_q_1_pi(p, p, rn, ODDFAC[k] * ODDFAC_INV[h] * ODDFAC_INV[k2],
                       ODDFAC_INV[k] * ODDFAC[h] * ODDFAC[k2],
                       (unsigned) BIN2(k, h));
  }
}
#endif

static void bin_bdiv(az_ptr r, u64 n, u64 k) {
  u64 x = n - k + 1, left = k, e2, bits = 0;
  int per = MIN(per_bits[arb_ilog2(n) + 1], 16);
  sz vn = 0, nn, rn, sl, dn, qn, i;
  lp v, num, q;
  az_t d;
  TMP_DECL;
  TMP_MARK;
  v = TMP_LIMBS(k / (u64) per + 2);
  while (left) {
    int c = (int) MIN((u64) per, left);
    limb f = prod_run(x, c);
    f >>= arb_ctz(f);
    v[vn++] = f;  bits += (u64) (LB - arb_clz(f));
    x += (u64) c;  left -= (u64) c;
  }
  az_init(d);
  if (k <= FAC_DIRECT) {
    d->cap = FAC_DIRECT / 2 + 35;
    d->d = TMP_LIMBS(d->cap);
    oddfac_direct(d, k, 0);
  } else {
    primes ps;
    sieve(&ps, k);
    oddfac(d, k, &ps);
    primes_free(&ps);
  }
  dn = ZN(d);
  e2 = (u64) arb_popc64(k) + (u64) arb_popc64(n - k) - (u64) arb_popc64(n);
  sl = (sz) (e2 / LB);
  qn = (sz) ((bits - ((u64) dn * LB - (u64) arb_clz(d->d[dn - 1])) + LB) / LB);
  if (qn < 120 && vn <= PROD_BC) {
    num = TMP_LIMBS(qn);
    num[0] = v[0];  nn = 1;
    for (i = 1; i < vn; i++) {
      sz w = MIN(nn, qn);
      limb c = an_mul_1(num, num, w, v[i]);
      if (nn < qn && c) num[nn++] = c;
    }
    an_zero(num + nn, qn - nn);
    q = z_room(r, qn + sl + 1);
    an_k.bdiv_rows(q + sl, num, qn, d->d, MIN(dn, qn), -arb_binv(d->d[0]));
    rn = an_norm(q + sl, qn);
  } else {
    num = TMP_LIMBS(vn + 1);
    nn = prod_limbs(num, v, vn);
    rn = nn - dn + 1;
    q = z_room(r, rn + sl + 1);
    an_divexact(q + sl, num, nn, d->d, dn);
    rn = an_norm(q + sl, rn);
  }
  if (e2 % LB) {
    limb c = an_lshift(q + sl, q + sl, rn, (unsigned) (e2 % LB));
    if (c) q[sl + rn++] = c;
  }
  an_zero(q, sl);
  r->n = (ptrdiff_t) (rn + sl);
  if (k > FAC_DIRECT) az_clear(d);
  TMP_FREE;
}

static void bin_primes(az_ptr r, u64 n, u64 k) {
  primes ps;
  pack t;
  sz i;
  u64 m = n - k, e2 = 0, q;
  sieve(&ps, n);
  t.v = arb_alloc_limbs(ps.n + 2);  t.n = 0;  t.acc = 1;
  e2 = (u64) arb_popc64(k) + (u64) arb_popc64(m) - (u64) arb_popc64(n);
  { sz lo = 0, hi = primes_upto(&ps, m), top = ps.n;
    u64 qn = 0, qk = 0;
    for (i = 0; i < ps.n; i++) if ((u64) ps.p[i] * ps.p[i] > n) break;
    lo = i;
    if (lo < hi) { qn = n / ps.p[lo];  qk = k / ps.p[lo]; }
    for (i = lo; i < hi; i++) {
      u64 p = ps.p[i];
      if (qn * p > n) { qn = n / p;  qk = k / p; }
      else if (qk * p > k) qk = k / p;
      if (n - qn * p < k - qk * p) pack_add(&t, (limb) p);
    }
    for (i = hi; i < top; i++) pack_add(&t, ps.p[i]);
    top = lo;
    ps.n = top;
  }
  for (i = 0; i < ps.n; i++) {
    u64 p = ps.p[i], pe = 1, a, b, br;
    a = n;  b = k;  br = 0;
    while (a) {
      u64 d = b % p + br;
      br = a % p < d;
      if (br) pe *= p;
      a /= p;  b /= p;
    }
    if (pe > 1) pack_add(&t, (limb) pe);
  }
  z_prod(r, &t);
  arb_free(t.v, (ps.n + 2) * sizeof (limb));
  primes_free(&ps);
  (void) q;
  if (e2) az_mul_2exp(r, r, e2);
}

#define BIN_QUAD_MAX (LB == 64 ? 65536 : 512)

static void bin_quad(az_ptr r, az_srcptr x, u64 k) {
  sz xn = ZN(x), pn, qn, L, nv, tn, j, e, o;
  u64 i, m = k / 2, w;
  limb a, b;
  clp xd = x->d;
  lp p, q, va, vb, t, * vp, * wp;
  sz * vs, * ws;
  TMP_DECL;
  TMP_MARK;
  p = TMP_LIMBS(2 * xn);
  an_sqr(p, xd, xn);
  a = an_submul_1(p, xd, xn, (limb) (k - 1));
  an_sub_1(p + xn, p + xn, xn, a);
  pn = an_norm(p, 2 * xn);
  q = TMP_LIMBS(2 * pn);
  an_sqr(q, p, pn);
  qn = an_norm(q, 2 * pn);
  L = qn + 2;
  nv = (sz) ((m + 1) / 2 + (k & 1));
  va = TMP_LIMBS(nv * L);  vb = TMP_LIMBS(nv * L);
  vp = (lp *) TMP_BYTES(2 * nv * (sz) sizeof (lp));  wp = vp + nv;
  vs = (sz *) TMP_BYTES(2 * nv * (sz) sizeof (sz));  ws = vs + nv;
  for (i = 0, j = 0; i < m; i += 2, j++) {
    lp g = va + j * L;
    a = (limb) (i * (k - 1 - i));
    if (i + 1 < m) {
      b = (limb) ((i + 1) * (k - 2 - i));
      an_copy(g, q, qn);  g[qn] = 0;
      an_add_1(g + pn, g + pn, qn + 1 - pn, an_addmul_1(g, p, pn, a + b));
      an_add_1(g, g, qn + 1, a * b);
      vs[j] = an_norm(g, qn + 1);
    } else {
      an_copy(g, p, pn);  g[pn] = 0;
      an_add_1(g, g, pn + 1, a);
      vs[j] = an_norm(g, pn + 1);
    }
    vp[j] = g;
  }
  if (k & 1) {
    lp g = va + j * L;
    an_sub_1(g, xd, xn, (limb) (k / 2));
    vs[j] = an_norm(g, xn);  vp[j] = g;  j++;
  }
  while (nv > 1) {
    for (j = 0, e = 0, o = 0; j < nv; j += 2, e++) {
      lp d = vb + o;
      if (j + 1 == nv) { an_copy(d, vp[j], vs[j]);  ws[e] = vs[j]; }
      else {
        if (vs[j] >= vs[j + 1]) an_mul(d, vp[j], vs[j], vp[j + 1], vs[j + 1]);
        else an_mul(d, vp[j + 1], vs[j + 1], vp[j], vs[j]);
        ws[e] = an_norm(d, vs[j] + vs[j + 1]);
      }
      wp[e] = d;  o += ws[e];
    }
    { lp * u = vp;  vp = wp;  wp = u; }
    { sz * u = vs;  vs = ws;  ws = u; }
    { lp u = va;  va = vb;  vb = u; }
    nv = e;
  }
  t = vp[0];  tn = vs[0];
  w = k - (u64) arb_popc((limb) k);
  if (w / LB) { t += w / LB;  tn -= (sz) (w / LB); }
  if (w % LB) an_rshift(t, t, tn, (unsigned) (w % LB));
  tn = an_norm(t, tn);
#if LB == 64
  if (k <= 20) {
    limb f = 1;
    lp rp = z_room(r, tn);
    for (i = 2; i <= k; i++) f *= (limb) i;
    an_divexact_1(rp, t, tn, f >> w);
    r->n = (ptrdiff_t) an_norm(rp, tn);
    TMP_FREE;
    return;
  }
#endif
  { az_t f;
    sz fn;
    lp rp;
    az_init(f);
    az_fac_u64(f, k);
    az_tdiv_q_2exp(f, f, w);
    fn = ZN(f);
    rp = z_room(r, tn - fn + 1);
    an_divexact(rp, t, tn, f->d, fn);
    r->n = (ptrdiff_t) an_norm(rp, tn - fn + 1);
    az_clear(f);
  }
  TMP_FREE;
}

static void bin_tree(az_ptr r, az_srcptr x, u64 k) {
  az_t t, f;
  u64 i, w;
  az_inits(t, f, NULL);
  if (!k) az_set_u64(t, 1);
  else {
    az_t * v = (az_t *) arb_alloc((sz) k * sizeof (az_t));
    for (i = 0; i < k; i++) { az_init(v[i]);  az_sub_u64(v[i], x, i); }
    for (w = 1; w < k; w *= 2)
      for (i = 0; i + w < k; i += 2 * w) az_mul(v[i], v[i], v[i + w]);
    az_swap(t, v[0]);
    for (i = 0; i < k; i++) az_clear(v[i]);
    arb_free(v, (sz) k * sizeof (az_t));
  }
  az_fac_u64(f, k);
  az_divexact(r, t, f);
  az_clears(t, f, NULL);
}

#if LB == 64
static const u32 BIN1_MAX[9] =
    { 0, 0, 0, 2642246, 65536, 7132, 1626, 566, 256 };
#endif

static NOINLINE void bin_big(az_ptr r, u64 n, u64 k) {
#if LB == 64
  if (k <= BIN_SMALLK) {
    lp p = z_room(r, bin_room(n, k));
    r->n = (ptrdiff_t) bin_limbs(p, n, k);
    return;
  }
  if (k <= 131) {
    lp p = z_room(r, BIN_W);
    sz rn = bin_inv_o(p, n, k);
    if (rn) { r->n = (ptrdiff_t) rn;  return; }
  }
#else
  if (n > LMAX) {
    Z_U64(x, n);
    bin_tree(r, x, k);
    return;
  }
  if (k <= BIN_SMALLK) { bin_bdiv(r, n, k);  return; }
#endif
  if (5 * k >= n && k > 100 + n / 16) bin_primes(r, n, k);
  else bin_bdiv(r, n, k);
}

void az_bin_uu(az_ptr r, u64 n, u64 k) {
  lp p;
  if (k > n) { r->n = 0;  return; }
  if (k > n - k) k = n - k;
  if (k <= 1) {
#if LB == 64
    z_need(r, 1)[0] = k ? n : 1;  r->n = 1;
#else
    az_set_u64(r, k ? n : 1);
#endif
    return;
  }
  if (n <= 67) {
#if LB == 64
    p = z_room(r, 1);
    p[0] = (ODDFAC[n] * ODDFAC_INV[k] * ODDFAC_INV[n - k]) << BIN2(n, k);
    r->n = 1;
#else
    (void) p;
    az_set_u64(r, (ODDFAC[n] * ODDFAC_INV[k] * ODDFAC_INV[n - k]) <<
               BIN2(n, k));
#endif
    return;
  }
#if LB == 64
  if (k <= 8 && (k == 2 ? n >> 32 == 0 : n < BIN1_MAX[k])) {
    p = z_room(r, 1);
    p[0] = (prod_run(n - k + 1, (int) k) >> (k - POPC7[k])) * ODDFAC_INV[k];
    r->n = 1;
    return;
  }
#endif
  bin_big(r, n, k);
}

void az_bin_u64(az_ptr r, az_srcptr n, u64 k) {
  az_t x;
  int neg = 0;
  if (n->n >= 0 && az_fits_u64(n)) { az_bin_uu(r, az_get_u64(n), k);  return; }
  az_init(x);
  az_set(x, n);
  if (n->n < 0) {
    az_neg(x, x);
    az_add_u64(x, x, k);
    az_sub_u64(x, x, 1);
    neg = k & 1;
    if (az_fits_u64(x)) {
      az_bin_uu(r, az_get_u64(x), k);
      if (neg) r->n = -r->n;
      az_clear(x);
      return;
    }
  }
  if (k >= 4 && k < BIN_QUAD_MAX) bin_quad(r, x, k);
  else bin_tree(r, x, k);
  if (neg) r->n = -r->n;
  az_clear(x);
}
