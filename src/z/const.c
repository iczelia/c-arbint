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
#include <math.h>

typedef void (* hterm)(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c);

static void hsplit(az_ptr P, az_ptr Q, az_ptr T, u64 a, u64 b, hterm f,
                   u64 c, int needp, size_t w) {
  az_t P2, Q2, T2;
  size_t k;
  u64 m;
  if (b - a == 1) {
    f(P, Q, T, a, c);
    az_mul(T, T, P);
    return;
  }
  m = a + (b - a) / 2;
  az_inits(P2, Q2, T2, NULL);
  hsplit(P, Q, T, a, m, f, c, 1, w);
  hsplit(P2, Q2, T2, m, b, f, c, needp, w);
  az_mul(T, T, Q2);  az_mul(T2, T2, P);  az_add(T, T, T2);
  if (needp) az_mul(P, P, P2);
  az_mul(Q, Q, Q2);
  az_clears(P2, Q2, T2, NULL);
  if ((k = az_nbits(Q)) > w) {
    k -= w;
    az_tdiv_q_2exp(Q, Q, k);  az_tdiv_q_2exp(T, T, k);
    if (needp) az_tdiv_q_2exp(P, P, k);
  }
}

static void prod3(az_ptr r, u64 x, u64 y, u64 z, int neg) {
  az_set_u64(r, x);  az_mul_u64(r, r, y);  az_mul_u64(r, r, z);
  if (neg) az_neg(r, r);
}

#define HSUM_GUARD 64

/*  s / Q = a(0) + T / Q for terms 1 <= k < n, to w bits.  */
static void hsum(az_ptr s, az_ptr Q, u64 n, hterm f, u64 c, u64 w) {
  az_t P, a;
  az_inits(P, a, NULL);
  if (n < 2) { az_set_u64(Q, 1);  s->n = 0; }
  else hsplit(P, Q, s, 1, n, f, c, 0, (size_t) (w + HSUM_GUARD));
  f(P, a, a, 0, c);
  az_addmul(s, a, Q);
  az_clears(P, a, NULL);
}

#define CHUD_C3 UINT64_C(10939058860032000)

static void t_pi(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c) {
  (void) c;
  prod3(p, 6 * k - 5, 2 * k - 1, 6 * k - 1, 1);
  prod3(q, k, k, k, 0);  az_mul_u64(q, q, CHUD_C3);
  az_set_u64(a, 545140134);  az_mul_u64(a, a, k);  az_add_u64(a, a, 13591409);
}

static void t_e(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c) {
  (void) c;
  az_set_u64(p, 1);  az_set_u64(q, k ? k : 1);  az_set_u64(a, 1);
}

static void t_atanh(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c) {
  az_set_u64(p, k ? 2 * k - 1 : 1);
  prod3(q, 2 * k + 1, c, c, 0);
  az_set_u64(a, 1);
}

static void t_zeta3(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c) {
  (void) c;
  prod3(p, k, k, k, 1);  az_mul_u64(p, p, k);  az_mul_u64(p, p, k);
  prod3(q, 2 * k + 1, 2 * k + 1, 2 * k + 1, 0);
  az_mul_u64(q, q, 2 * k + 1);  az_mul_u64(q, q, 64 * k + 32);
  az_set_u64(a, 205 * k + 250);  az_mul_u64(a, a, k);  az_add_u64(a, a, 77);
}

static void t_catalan(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 c) {
  (void) c;
  prod3(p, k, k, k, 0);  az_mul_u64(p, p, 64 * k - 32);
  prod3(q, 6 * k + 5, 6 * k + 5, 6 * k + 1, 0);
  az_mul_u64(q, q, 54 * k + 9);
  az_set_u64(a, 580 * k + 976);  az_mul_u64(a, a, k);  az_add_u64(a, a, 411);
}

#define CONST_TAB_BITS 4096
#define CONST_TAB_LIMBS 65

static const u64 CONST_TAB[7][CONST_TAB_LIMBS] = {
  {
    UINT64_C(0x075372c980991b7b), UINT64_C(0xdb0fead349f1c09b),
    UINT64_C(0x37d0d724d00a1248), UINT64_C(0x1bfedf72429b023d),
    UINT64_C(0x4ed3aa62363f7706), UINT64_C(0x401a449f56c16aa6),
    UINT64_C(0xe06f75d885c12073), UINT64_C(0x7d84a5c33b8b5ebe),
    UINT64_C(0x8cee8619456f9fb4), UINT64_C(0x66ca593e82430e88),
    UINT64_C(0xa1f1651d39af0176), UINT64_C(0xba3bf0507efb2a98),
    UINT64_C(0x6eef0b6c137a3be4), UINT64_C(0x960fa728ab5133a3),
    UINT64_C(0x6a51a0d2d8542f68), UINT64_C(0x670c9c61abd388f0),
    UINT64_C(0x21c66842f6e96c9a), UINT64_C(0x69c8f04a9e1f9b5e),
    UINT64_C(0x2e0b4482a4842004), UINT64_C(0x0f6d6ff383f44239),
    UINT64_C(0x23893e81d396acc5), UINT64_C(0xdc262302eb651b88),
    UINT64_C(0xef845d5de98575b1), UINT64_C(0x487cac605dec8032),
    UINT64_C(0x61d809ccfb21a991), UINT64_C(0xc4bfe81b66282193),
    UINT64_C(0x3b8f48986b4bb9af), UINT64_C(0x7a32538128958677),
    UINT64_C(0xafd6ba336c24cf5c), UINT64_C(0xce5c3e169b87931e),
    UINT64_C(0x2ba9c55d741831f6), UINT64_C(0xb3ee1411636fbc2a),
    UINT64_C(0xa15486af7c72e993), UINT64_C(0xb4cc5c341141e8ce),
    UINT64_C(0x55ca396a2aab10b6), UINT64_C(0x5748986263e81440),
    UINT64_C(0xe65525f3aa55ab94), UINT64_C(0x78af2fda55605c60),
    UINT64_C(0xd71577c1bd314b27), UINT64_C(0x6c9e0e8bb01e8a3e),
    UINT64_C(0x8e79dcb0603a180e), UINT64_C(0xca417918b8db38ef),
    UINT64_C(0xc5d1b023286085f0), UINT64_C(0x9c30d5392af26013),
    UINT64_C(0x7b54a41dc25a59b5), UINT64_C(0x718bcd5882154aee),
    UINT64_C(0x0d95748f728eb658), UINT64_C(0xa458fea3f4933d7e),
    UINT64_C(0x636920d871574e69), UINT64_C(0x0801f2e2858efc16),
    UINT64_C(0x24a19947b3916cf7), UINT64_C(0xba7c9045f12c7f99),
    UINT64_C(0xb8e1afed6a267e96), UINT64_C(0x2ffd72dbd01adfb7),
    UINT64_C(0xd1310ba698dfb5ac), UINT64_C(0x9216d5d98979fb1b),
    UINT64_C(0x3f84d5b5b5470917), UINT64_C(0xc0ac29b7c97c50dd),
    UINT64_C(0xbe5466cf34e90c6c), UINT64_C(0x452821e638d01377),
    UINT64_C(0x082efa98ec4e6c89), UINT64_C(0xa4093822299f31d0),
    UINT64_C(0x13198a2e03707344), UINT64_C(0x243f6a8885a308d3),
    UINT64_C(0x0000000000000003)
  },
  {
    UINT64_C(0x399df4b0e14ca8e8), UINT64_C(0x2ff592d9140db1e9),
    UINT64_C(0x1a2801f978376408), UINT64_C(0x36d6a147d1060b87),
    UINT64_C(0x3b26d569fe2291ad), UINT64_C(0x2a0a47373b25f73e),
    UINT64_C(0xa93b3aa7e6342b30), UINT64_C(0x6876e4f5c50000f0),
    UINT64_C(0x24a6668ccf2e2de8), UINT64_C(0xb71de3e5c6b400e0),
    UINT64_C(0xa41d802a4604c311), UINT64_C(0xb5a87804b679a0ca),
    UINT64_C(0xc4d7221bbed0c62b), UINT64_C(0x1fd56e95f8c731e9),
    UINT64_C(0xdd8f3c75540d0012), UINT64_C(0xb1f57d0b5a7db461),
    UINT64_C(0xe4c3a79396215eda), UINT64_C(0xb9bd4b0c5937d3ed),
    UINT64_C(0x979074ad9a787bc5), UINT64_C(0xf06c83b8ff5675f0),
    UINT64_C(0x2af341afe94f77bc), UINT64_C(0x76fe690b57112138),
    UINT64_C(0xaf14865e6c37ab68), UINT64_C(0xa1b4af1488d8e836),
    UINT64_C(0x72ba0aae7277da7b), UINT64_C(0x93cb8879c7d52ffd),
    UINT64_C(0xd3f5114b8b5d374d), UINT64_C(0xd04c324ef10de513),
    UINT64_C(0xbbf84c26144e49c2), UINT64_C(0x6632c3eb061b6472),
    UINT64_C(0xeb64749a47dfdfb9), UINT64_C(0x86d1bf275b9b241d),
    UINT64_C(0xf0d3d37be67008e1), UINT64_C(0x78d56ced94640d6e),
    UINT64_C(0x21ad08e1847f3f73), UINT64_C(0x1bcd289b06cbbfea),
    UINT64_C(0x163bc60df45a0ecb), UINT64_C(0xeed7f2f0bb088017),
    UINT64_C(0x0ff8ec6d31beb5cc), UINT64_C(0x393c48cbbbca060f),
    UINT64_C(0x45cbfa73a6160ffe), UINT64_C(0x00d01334a0d0bd86),
    UINT64_C(0x780bf38737df8bb3), UINT64_C(0x2c1e9f23b829b5c2),
    UINT64_C(0xb95bb79d8dcaec64), UINT64_C(0x753d0a8f78e537d2),
    UINT64_C(0xe5ab6add835fd1a0), UINT64_C(0x4422a52ecb238fee),
    UINT64_C(0xf02ac60acc93ed87), UINT64_C(0xc2b3293d20e9e5ea),
    UINT64_C(0x77c56284dab79cd4), UINT64_C(0x8a9a276bcfbfa1c8),
    UINT64_C(0x613c31c3839a2ddf), UINT64_C(0xd55c4d79fd5f24d6),
    UINT64_C(0x158d9554f7b46bce), UINT64_C(0x90cfd47d7c19bb42),
    UINT64_C(0x4f7c7b5757f59584), UINT64_C(0xda06c80abb1185eb),
    UINT64_C(0xf4bf8d8d8c31d763), UINT64_C(0x324e7738926cfbe5),
    UINT64_C(0xa784d9045190cfef), UINT64_C(0x62e7160f38b4da56),
    UINT64_C(0xbf7158809cf4f3c7), UINT64_C(0xb7e151628aed2a6a),
    UINT64_C(0x0000000000000002)
  },
  {
    UINT64_C(0x175eb4afc8daadd8), UINT64_C(0xf07afff3a892374e),
    UINT64_C(0x8f6826250dea891e), UINT64_C(0xcecb72f19c38339d),
    UINT64_C(0x5f6f7cebac9f45ae), UINT64_C(0x6c472096e76115c0),
    UINT64_C(0x972cd18bfbbd9d42), UINT64_C(0x0ab111bbbd67c724),
    UINT64_C(0x473826fda0c238b9), UINT64_C(0x61c1696dd24aaebd),
    UINT64_C(0x156e0c292413d5e3), UINT64_C(0x95184460dc4e7487),
    UINT64_C(0xd7622658901e646a), UINT64_C(0xef2f0ce2d7373958),
    UINT64_C(0x2ac5b61cc4e9207c), UINT64_C(0x57339ba2beba7d05),
    UINT64_C(0x0060e49908391a0c), UINT64_C(0x621363196af50302),
    UINT64_C(0x05c128d53d0bd2f9), UINT64_C(0x36e02b20cee886b9),
    UINT64_C(0x0bbb16faf3d949f2), UINT64_C(0x422183edc9942109),
    UINT64_C(0x5e9222b88c66d3c5), UINT64_C(0x61affd446b1ca3cf),
    UINT64_C(0x268a5c1f9538b982), UINT64_C(0x8d6f5177fbcf0755),
    UINT64_C(0xa17293d1228a4ef9), UINT64_C(0x44a02554731cdc8e),
    UINT64_C(0x96d4e6d330af889b), UINT64_C(0x5570b6c68f969834),
    UINT64_C(0x7598a1951ae273ee), UINT64_C(0x4d162db3b365853d),
    UINT64_C(0x5f50b5185064c18b), UINT64_C(0x078f735d1b2db31b),
    UINT64_C(0xae313cdb6c606cb1), UINT64_C(0x955d5179b1e17b9d),
    UINT64_C(0x0c480a5417350d2c), UINT64_C(0x074db6015cfe7aa3),
    UINT64_C(0x6a9c7f8a5e148e82), UINT64_C(0x25669b333564a337),
    UINT64_C(0x4c1a1e0bd1d6095d), UINT64_C(0xcccc4e659393514c),
    UINT64_C(0xc943e732b479cd33), UINT64_C(0x17460775db8990e5),
    UINT64_C(0x7d2e23de1400b396), UINT64_C(0xee569d6dfc1efa15),
    UINT64_C(0x610d30f88fe551a2), UINT64_C(0x07f4ca11fb5bfb90),
    UINT64_C(0xda2d97c50f3fd5c6), UINT64_C(0x655fa1872f20e3a2),
    UINT64_C(0xf5dfa6bd38303248), UINT64_C(0x72ce87b19d6548ca),
    UINT64_C(0x256fa0ec7657f74b), UINT64_C(0xb9ea9bc3b136603b),
    UINT64_C(0x1acbda11317c387e), UINT64_C(0x3e96ca16224ae8c5),
    UINT64_C(0x27573b291169b825), UINT64_C(0xed2eae35c1382144),
    UINT64_C(0x559552fb4afa1b10), UINT64_C(0xe7b876206debac98),
    UINT64_C(0x8a0d175b8baafa2b), UINT64_C(0x40f343267298b62d),
    UINT64_C(0xc9e3b39803f2f6af), UINT64_C(0xb17217f7d1cf79ab),
    UINT64_C(0x0000000000000000)
  },
  {
    UINT64_C(0x399a2baaea0f1fe3), UINT64_C(0xe071296d4f527a9a),
    UINT64_C(0x22a4fd7d78edbad2), UINT64_C(0x8b5bfa44e23a78f9),
    UINT64_C(0x2d03b5e95b1b3736), UINT64_C(0x12e0cc0401afc189),
    UINT64_C(0x6f96a6a59ff7715f), UINT64_C(0xfcc1971033f3bb20),
    UINT64_C(0x26fdd4bed77ecd4f), UINT64_C(0xa8db3b32cb56b96e),
    UINT64_C(0xf0498722cf936ab5), UINT64_C(0x7cf32ecc62769276),
    UINT64_C(0x401be2d2f85168ab), UINT64_C(0x675b483a8b7bf4af),
    UINT64_C(0xd94937063059fa1a), UINT64_C(0xb5a6c4f70680dcc2),
    UINT64_C(0xd0b1637be28f14b7), UINT64_C(0xdbfcd8f6c02daccf),
    UINT64_C(0x83670981e52a5dbf), UINT64_C(0x087bd782c0104282),
    UINT64_C(0x7be16817ad58c8e9), UINT64_C(0x3f3420c929ecca9b),
    UINT64_C(0x298b46391e3def56), UINT64_C(0x357a10fc8190ae5c),
    UINT64_C(0x7c74d9b08198e0d1), UINT64_C(0xf193aa01b8661598),
    UINT64_C(0xa9981294c93b0f72), UINT64_C(0xd792c7230396842a),
    UINT64_C(0xedc3f368b5ccb51e), UINT64_C(0x250985e06449e9b8),
    UINT64_C(0xe60a9e3291777f20), UINT64_C(0xbe672397da5d3cd8),
    UINT64_C(0x32c119b586e9923b), UINT64_C(0xb5afefff6086e829),
    UINT64_C(0x8e295c03ff78b6c6), UINT64_C(0xddf8dd813a50e583),
    UINT64_C(0xa527aaab7da7a297), UINT64_C(0xa2011fc5ec366d42),
    UINT64_C(0xe12323497ebc6f2b), UINT64_C(0xf7f4f145d239b5b8),
    UINT64_C(0xbe2121baa6dd0078), UINT64_C(0xd1fea5b7ac9c4182),
    UINT64_C(0x15d973789a0ce76f), UINT64_C(0x902fcf30785049a9),
    UINT64_C(0x6c74a3a95f53f703), UINT64_C(0x91fb2c9a5e31753f),
    UINT64_C(0x7356d0b9a89c5866), UINT64_C(0x891e3f2ab4ebba62),
    UINT64_C(0x1a7a963a4c17a607), UINT64_C(0x6c22c15f57b7883d),
    UINT64_C(0x3a4cda3511e2713d), UINT64_C(0x299ecd6c8d814216),
    UINT64_C(0x4586ed2748671eef), UINT64_C(0xbd9b3ac12acf1be9),
    UINT64_C(0xd96a9b0ec360c7ef), UINT64_C(0xe0b3e28a2a324479),
    UINT64_C(0xee3de2100b945b59), UINT64_C(0xb1889061042f8b6b),
    UINT64_C(0x31c32f00b17c35a0), UINT64_C(0x58bc0b5ec6a04173),
    UINT64_C(0x0f187a0807c0b5ca), UINT64_C(0x8a3fb3e76977e43a),
    UINT64_C(0xa95b58ae0b4c28a3), UINT64_C(0x4d763776aaa2b05b),
    UINT64_C(0x0000000000000002)
  },
  {
    UINT64_C(0x4490328defb91c6a), UINT64_C(0x5cb8b299f2d57394),
    UINT64_C(0xb3a05fcf12ad3343), UINT64_C(0x73efa93338914f04),
    UINT64_C(0x6f6d9eb8e458c3d9), UINT64_C(0xe7aa4033cec24672),
    UINT64_C(0x10c83450479ac519), UINT64_C(0xa6655c13ba006f44),
    UINT64_C(0xa748194ca3413902), UINT64_C(0xe0ae46a6b388d1d1),
    UINT64_C(0xfee8c36478bf6391), UINT64_C(0x3dc48cbf9e636ee6),
    UINT64_C(0x158cd54bea08ddbe), UINT64_C(0xbf1f77db0a14b1fe),
    UINT64_C(0x312864a6bd580e4e), UINT64_C(0x15269b8464e9222c),
    UINT64_C(0x4357971517ca94d0), UINT64_C(0x80ced13f24cdba47),
    UINT64_C(0x783e1d34c3ff818e), UINT64_C(0xce7cd03ae7e2c727),
    UINT64_C(0xe56d7f068c173e36), UINT64_C(0xaa323e143288bd23),
    UINT64_C(0x1e6bdd0d38de8c47), UINT64_C(0x0992006893321df4),
    UINT64_C(0x70994b343ac26c4b), UINT64_C(0xb5e62e3f0fb993ea),
    UINT64_C(0x83ade99b4ec71737), UINT64_C(0xacff7706958a2c7a),
    UINT64_C(0xc50d8bc8b5d15f6a), UINT64_C(0x8b2db5c99007777d),
    UINT64_C(0xe9d4ae221435328c), UINT64_C(0x8a4de4ad22001ee2),
    UINT64_C(0x330fe3228e621ec1), UINT64_C(0x18dbb5ab7f14878c),
    UINT64_C(0x3a465a0c0f53243c), UINT64_C(0x105c7051c18b2178),
    UINT64_C(0xd62a4c28496fcae0), UINT64_C(0x6f8eb2f99046785c),
    UINT64_C(0x41f5d6e48faa2d0c), UINT64_C(0xbf9fe16dc929d7e7),
    UINT64_C(0xa3210f17c00314fe), UINT64_C(0xdd7a128b12e60732),
    UINT64_C(0xba639bdc453b0c5a), UINT64_C(0xc6b893a6ae6f64e4),
    UINT64_C(0xd18df115277cd733), UINT64_C(0x1b5934c1418e9989),
    UINT64_C(0xab5587bd7a843172), UINT64_C(0xf3d4ba024a6c3a29),
    UINT64_C(0xdba7ece780f6f686), UINT64_C(0xafcf79353b7bb3ca),
    UINT64_C(0xdf49f4a690221131), UINT64_C(0xde6e99e6f9d5d3f0),
    UINT64_C(0xb6cdcda294963778), UINT64_C(0xa4ba636e66a29213),
    UINT64_C(0xcc359617f1feb0ef), UINT64_C(0xd00d6c2b64aa702d),
    UINT64_C(0x75c783f0c7a8bc2e), UINT64_C(0x17556a352a65193f),
    UINT64_C(0x94a06c3009988219), UINT64_C(0xd04e653afb2ce61e),
    UINT64_C(0xd149c7ab12d7f6b8), UINT64_C(0x180b7db17493405d),
    UINT64_C(0x71715c59e6907f1b), UINT64_C(0x33ba004f00621383),
    UINT64_C(0x0000000000000001)
  },
  {
    UINT64_C(0xfa36421e9dc67624), UINT64_C(0x31453cc46294d65d),
    UINT64_C(0x4d4ee9677561302d), UINT64_C(0xe8f72e1556e4c8b6),
    UINT64_C(0x709ab65fe92d90ab), UINT64_C(0xcf4a5f255dcc77c0),
    UINT64_C(0x9a69e33fedc6cbf5), UINT64_C(0xb23fc8233c0cb8f9),
    UINT64_C(0xc43a95391333ddab), UINT64_C(0x6427262940f0da3a),
    UINT64_C(0x9794567da609e2b5), UINT64_C(0x53109dced16da14c),
    UINT64_C(0x7acde143c3adeb0d), UINT64_C(0x5c1933fb3ab734a4),
    UINT64_C(0xae394f13efe44097), UINT64_C(0xc1f3bc53ff2be9ce),
    UINT64_C(0x1a483b0068230725), UINT64_C(0x9e8c033adeda0f42),
    UINT64_C(0xa1c6420f3f3c353a), UINT64_C(0x4472c1a23c2e5ba7),
    UINT64_C(0x51e33c1a0d3c4e11), UINT64_C(0x23f46069a94084ab),
    UINT64_C(0x747e070d0677188a), UINT64_C(0x60a488cd45562790),
    UINT64_C(0x7d028e8d27fb550f), UINT64_C(0x31ac4ce8f48c4876),
    UINT64_C(0xcc74f3db2950db61), UINT64_C(0x727c8ee590768006),
    UINT64_C(0x902f8278626f5150), UINT64_C(0xbecb8f04d62cb5cb),
    UINT64_C(0x2c3fc3eae220797e), UINT64_C(0x53813268ef233dcb),
    UINT64_C(0xa7a8fb50b34791b8), UINT64_C(0x01839550e46a9b11),
    UINT64_C(0x310315a6293c127a), UINT64_C(0xe7ea092be912e1db),
    UINT64_C(0x84aeeabaa5163dfd), UINT64_C(0xf7921cdc86e68544),
    UINT64_C(0x2bf626b2057fdc67), UINT64_C(0x7f63350ea8d3203e),
    UINT64_C(0xde354e1d1ad9cee1), UINT64_C(0x460ded3847257a8e),
    UINT64_C(0x333b991ff2c977b1), UINT64_C(0x35f3fe5c5f62f45b),
    UINT64_C(0xe2d9689c760e1f3d), UINT64_C(0x912b35d8a5d650d1),
    UINT64_C(0x46d11a2a0cee24dd), UINT64_C(0x63ba76a877a39b64),
    UINT64_C(0x76669af919aece87), UINT64_C(0x8c37800513b3a8dd),
    UINT64_C(0x43759a75680d01c6), UINT64_C(0x7c6e6898f5a0182d),
    UINT64_C(0x7ff4ff46738f8e5a), UINT64_C(0xda255282ce0920a1),
    UINT64_C(0xcfdec842b851f77b), UINT64_C(0x6f6de500cb94f358),
    UINT64_C(0x58bb20c7f2063a6c), UINT64_C(0xec95f8da12f16bfc),
    UINT64_C(0x8f924d663f739c42), UINT64_C(0x94dc058a46eec585),
    UINT64_C(0x94a263e5a3ccd76f), UINT64_C(0x3ec43e1381c2ff80),
    UINT64_C(0x215822e37d32d0c6), UINT64_C(0xea7cb89f409ae845),
    UINT64_C(0x0000000000000000)
  },
  {
    UINT64_C(0x63a91f916aa7b253), UINT64_C(0xfb6a91c35f67b951),
    UINT64_C(0x1b34c7b9342a13e3), UINT64_C(0x3440b10921fb2536),
    UINT64_C(0x6ab26c11890ea9e6), UINT64_C(0x298c94ecfa77dbb0),
    UINT64_C(0xe29b7929c3bfbcf4), UINT64_C(0x166330fbef5f3cdb),
    UINT64_C(0x30456f98340336e1), UINT64_C(0xb6e79cf67655f072),
    UINT64_C(0x0c3f5be7d44c6937), UINT64_C(0x31072b10e0421838),
    UINT64_C(0xf17903f4e1f3a067), UINT64_C(0x98bb22aa7ec1b6d0),
    UINT64_C(0x9ad030aaba5f3a57), UINT64_C(0x1b32e5e8d8036214),
    UINT64_C(0x81ccae83512b3051), UINT64_C(0x81b5753ea8427633),
    UINT64_C(0x542e9f722bce15a3), UINT64_C(0x92bf52225a2b38e6),
    UINT64_C(0x81c1a48e439cd03a), UINT64_C(0x1baf84dbb6612b78),
    UINT64_C(0xe9cc3d1737fb2817), UINT64_C(0x818bd3075ad1f5c7),
    UINT64_C(0x4068bbcafea32a67), UINT64_C(0xb7a661e5c26e5421),
    UINT64_C(0x7f18b93ef5389130), UINT64_C(0xd0d6234217fcc003),
    UINT64_C(0x9f9c7ccc69ddf172), UINT64_C(0x6223b2f09215f371),
    UINT64_C(0xe528fdf1b05e5b25), UINT64_C(0xaea1c4bb6fe9554e),
    UINT64_C(0xaf2890487031f9c0), UINT64_C(0xc5d238d0744db679),
    UINT64_C(0xe11df2424f1b66c2), UINT64_C(0x7c555302d2238d8c),
    UINT64_C(0x4c4d8c4f13edf604), UINT64_C(0x8e704b7c5c40bf30),
    UINT64_C(0x2741e53865f004cc), UINT64_C(0x7db2db49ee52e018),
    UINT64_C(0x32fab2c7448f2a05), UINT64_C(0xc083f22ad3ee591c),
    UINT64_C(0x6fcaabccc9b31959), UINT64_C(0x0365594964b83989),
    UINT64_C(0x5a7bd46931ced822), UINT64_C(0x7cfde60ee741e5d8),
    UINT64_C(0x8fc28658e80567a4), UINT64_C(0xb54fe70e63e6d09f),
    UINT64_C(0x961542a3ce3bea5d), UINT64_C(0x5e6ac2f0bd61c746),
    UINT64_C(0x3ec7c27182797722), UINT64_C(0xd2a1ea1de62ff864),
    UINT64_C(0x0c09d4c8b6b7b86f), UINT64_C(0x8a96d1567899aaae),
    UINT64_C(0xdbe7bf38154b36cf), UINT64_C(0x58deb878cc86d733),
    UINT64_C(0xe43b4673d74bafea), UINT64_C(0x1056ae9132135a08),
    UINT64_C(0xd0649ccb621057d1), UINT64_C(0x8e4b59fa03a9f0ee),
    UINT64_C(0x0c03df34709affbd), UINT64_C(0xa1cecc3af65cc019),
    UINT64_C(0xd1be3f810152cb56), UINT64_C(0x93c467e37db0c7a4),
    UINT64_C(0x0000000000000000)
  }
};

#define CONST_GUARD 64
#define CONST_ERR 10

static void atanh_fix(az_ptr r, u64 m, u64 w) {
  az_t s, Q;
  u64 n = (w + 64) / (2 * (u64) arb_ilog2(m)) + 4;
  az_inits(s, Q, NULL);
  hsum(s, Q, n, t_atanh, m, w);
  az_mul_2exp(s, s, w);
  az_mul_u64(Q, Q, m);
  az_fdiv_q(r, s, Q);
  az_clears(s, Q, NULL);
}

static void lin_atanh(az_ptr r, const u64 * m, const i64 * c, int n, u64 w) {
  az_t t;
  int i;
  az_init(t);
  r->n = 0;
  for (i = 0; i < n; i++) {
    atanh_fix(t, m[i], w);
    if (c[i] < 0) az_submul_u64(r, t, (u64) -c[i]);
    else az_addmul_u64(r, t, (u64) c[i]);
  }
  az_clear(t);
}

enum { C_PI, C_E, C_LOG2, C_LOG10, C_ZETA3, C_CATALAN, C_EULER };

/*  floor(c 2^w) within 2^CONST_ERR for the constant number i.  */
static void const_fix(az_ptr r, int i, u64 w);

typedef struct { az_t P, Q, D, C, T, V; } gnode;

static void gnode_init(gnode * g) {
  az_inits(g->P, g->Q, g->D, g->C, g->T, g->V, NULL);
}

static void gnode_clear(gnode * g) {
  az_clears(g->P, g->Q, g->D, g->C, g->T, g->V, NULL);
}

static void cut(az_ptr x, size_t k) { az_tdiv_q_2exp(x, x, k); }

static void gsplit(gnode * x, u64 a, u64 b, u64 n2, int needp, size_t w) {
  gnode y;
  az_t t;
  size_t k;
  u64 m;
  if (b - a == 1) {
    az_set_u64(x->P, n2);  az_set_u64(x->Q, a);  az_mul_u64(x->Q, x->Q, a);
    az_set_u64(x->D, a);  az_set_u64(x->C, 1);
    az_set_u64(x->T, n2);  az_set_u64(x->V, n2);
    return;
  }
  m = a + (b - a) / 2;
  gnode_init(&y);
  az_init(t);
  gsplit(x, a, m, n2, 1, w);
  gsplit(&y, m, b, n2, needp, w);
  az_mul(t, x->P, x->C);  az_mul(t, t, y.T);
  az_mul(x->V, x->V, y.Q);  az_add(x->V, x->V, t);  az_mul(x->V, x->V, y.D);
  az_mul(t, x->P, x->D);  az_addmul(x->V, t, y.V);
  az_mul(x->T, x->T, y.Q);  az_addmul(x->T, x->P, y.T);
  az_mul(x->C, x->C, y.D);  az_addmul(x->C, y.C, x->D);
  if (needp) az_mul(x->P, x->P, y.P);
  az_mul(x->Q, x->Q, y.Q);  az_mul(x->D, x->D, y.D);
  az_clear(t);
  gnode_clear(&y);
  if ((k = az_nbits(x->Q)) > w) {
    k -= w;
    cut(x->Q, k);  cut(x->T, k);  cut(x->V, k);  if (needp) cut(x->P, k);
  }
  if ((k = az_nbits(x->D)) > w) {
    k -= w;
    cut(x->D, k);  cut(x->C, k);  cut(x->V, k);
  }
}

static void t_bmc(az_ptr p, az_ptr q, az_ptr a, u64 k, u64 n) {
  prod3(p, 2 * k - 1, 2 * k - 1, 2 * k - 1, 0);
  prod3(q, 32 * k, n, n, 0);
  az_set_u64(a, 1);
}

static void euler_fix(az_ptr r, u64 w) {
  gnode x;
  az_t t, u, sc, qc;
  u64 p = 0, n = 1, K;
  int three = 0;
  double tg = 0.0866 * (double) (w + 16), ln, l0;
  while ((double) n < tg) {
    if (!three && (double) (3 * n / 2) >= tg && n >= 2) {
      n = 3 * n / 2;  three = 1;
    }
    else { n = (three ? 2 * n / 3 : n) * 2;  p++;  three = 0; }
  }
  ln = log((double) n);
  l0 = 2 * ((double) n * ln - lgamma((double) n + 1));
  for (K = n; 2 * ((double) K * ln - lgamma((double) K + 1)) - l0 +
       log(log((double) K) + 1) > -((double) w + 24) * 0.6931471805599453; K++) ;
  gnode_init(&x);
  az_inits(t, u, sc, qc, NULL);
  gsplit(&x, 1, K + 2, n * n, 0, (size_t) (w + HSUM_GUARD));
  hsum(sc, qc, 2 * n + 1, t_bmc, n, w);
  az_add(x.T, x.Q, x.T);
  az_mul_2exp(x.V, x.V, w);
  az_mul(t, x.D, x.T);
  az_fdiv_q(r, x.V, t);
  az_mul(t, x.Q, x.Q);  az_mul(t, t, sc);  az_mul_2exp(t, t, w);
  az_mul(u, x.T, x.T);  az_mul(u, u, qc);  az_mul_u64(u, u, 4 * n);
  az_fdiv_q(t, t, u);
  az_sub(r, r, t);
  const_fix(t, C_LOG2, w);
  az_submul_u64(r, t, p);
  if (three) { atanh_fix(t, 5, w);  az_submul_u64(r, t, 2); }
  az_clears(t, u, sc, qc, NULL);
  gnode_clear(&x);
}

static void const_fix(az_ptr r, int i, u64 w) {
  static const u64 l2m[3] = { 26, 4801, 8749 }, l10m[3] = { 31, 49, 161 };
  static const i64 l2c[3] = { 18, -2, 8 }, l10c[3] = { 46, 34, 20 };
  az_t s, Q, t;
  u64 n;
  az_inits(s, Q, t, NULL);
  switch (i) {
  case C_PI:
    n = (w + 64) / 47 + 4;
    hsum(s, Q, n, t_pi, 0, w);
    az_set_u64(t, 10005);  az_mul_2exp(t, t, 2 * w);  az_sqrt(t, t);
    az_mul(t, t, Q);  az_mul_u64(t, t, 426880);
    az_fdiv_q(r, t, s);
    break;
  case C_E:
    for (n = 1, t->n = 0; (u64) t->n < w + 64; n++) t->n += arb_ilog2(n);
    hsum(s, Q, n, t_e, 0, w);
    az_mul_2exp(s, s, w);
    az_fdiv_q(r, s, Q);
    break;
  case C_LOG2:  lin_atanh(r, l2m, l2c, 3, w);  break;
  case C_LOG10:  lin_atanh(r, l10m, l10c, 3, w);  break;
  case C_ZETA3:
    n = (w + 64) / 10 + 4;
    hsum(s, Q, n, t_zeta3, 0, w);
    az_mul_2exp(s, s, w);  az_mul_2exp(Q, Q, 6);
    az_fdiv_q(r, s, Q);
    break;
  case C_EULER:  euler_fix(r, w);  break;
  case C_CATALAN:
    n = (w + 64) * 10 / 74 + 4;
    hsum(s, Q, n, t_catalan, 0, w);
    az_mul_2exp(s, s, w);  az_mul_u64(Q, Q, 450);
    az_fdiv_q(r, s, Q);
    break;
  }
  az_clears(s, Q, t, NULL);
}

static void const_get(az_ptr r, int i, u64 b) {
  az_t x, y;
  u64 g = CONST_GUARD;
  if (b <= CONST_TAB_BITS) {
    u64 s = CONST_TAB_BITS - b;
    sz k = (sz) (s / 64), n = CONST_TAB_LIMBS - k, j;
    lp p = z_room(r, n * (64 / LB));
#if LB == 64
    Fj(n, p[j] = CONST_TAB[i][k + j]);
#else
    Fj(n, p[2 * j] = (limb) CONST_TAB[i][k + j];
          p[2 * j + 1] = (limb) (CONST_TAB[i][k + j] >> 32));
#endif
    r->n = (ptrdiff_t) an_norm(p, n * (64 / LB));
    az_tdiv_q_2exp(r, r, s % 64);
    return;
  }
  az_inits(x, y, NULL);
  for (;;) {
    const_fix(x, i, b + g);
    az_sub_u64(y, x, (u64) 1 << CONST_ERR);  az_fdiv_q_2exp(y, y, g);
    az_add_u64(x, x, (u64) 1 << CONST_ERR);  az_fdiv_q_2exp(x, x, g);
    if (!az_cmp(x, y)) break;
    g *= 2;
  }
  az_swap(r, x);
  az_clears(x, y, NULL);
}

void az_const_pi(az_ptr r, uint64_t b) { const_get(r, C_PI, b); }
void az_const_e(az_ptr r, uint64_t b) { const_get(r, C_E, b); }
void az_const_log2(az_ptr r, uint64_t b) { const_get(r, C_LOG2, b); }
void az_const_log10(az_ptr r, uint64_t b) { const_get(r, C_LOG10, b); }
void az_const_zeta3(az_ptr r, uint64_t b) { const_get(r, C_ZETA3, b); }
void az_const_catalan(az_ptr r, uint64_t b) { const_get(r, C_CATALAN, b); }
void az_const_euler(az_ptr r, uint64_t b) { const_get(r, C_EULER, b); }
