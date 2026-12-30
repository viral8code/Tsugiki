using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 詰めた k-mer を、値をよく混ぜたハッシュで比べるもの
    /// </summary>
    /// <remarks>
    /// 既定のハッシュは、上と下の 32 ビットの排他的論理和をとる。1 塩基を 2 ビットに詰めた値では、GTGTGT のような繰り返しと、その 1 塩基違いが同じハッシュに集まり、表を引くのが何倍も遅くなる。
    /// </remarks>
    internal sealed class KmerComparer : IEqualityComparer<ulong>, IEqualityComparer<UInt128>, IEqualityComparer<両向きのkmer>
    {
        #region 定数

        /// <summary>
        /// 使い回す実体
        /// </summary>
        public static readonly KmerComparer S_共通 = new();

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 使い回すので、外からは作らせない
        /// </summary>
        private KmerComparer()
        {
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 値を散らす
        /// </summary>
        /// <param name="p_値">詰めた k-mer</param>
        /// <returns>64 ビットのハッシュ</returns>
        public static ulong Get_ハッシュ(UInt128 p_値)
        {
            var l_値 = ((ulong)p_値 * 0x9E37_79B9_7F4A_7C15UL) ^ (ulong)(p_値 >> 64);
            l_値 = (l_値 ^ (l_値 >> 30)) * 0xBF58_476D_1CE4_E5B9UL;
            return l_値 ^ (l_値 >> 31);
        }

        /// <inheritdoc/>
        public bool Equals(ulong p_左, ulong p_右)
        {
            return p_左 == p_右;
        }

        /// <inheritdoc/>
        public int GetHashCode(ulong p_値)
        {
            return (int)Get_ハッシュ(p_値);
        }

        /// <inheritdoc/>
        public bool Equals(UInt128 p_左, UInt128 p_右)
        {
            return p_左 == p_右;
        }

        /// <inheritdoc/>
        public int GetHashCode(UInt128 p_値)
        {
            return (int)Get_ハッシュ(p_値);
        }

        /// <inheritdoc/>
        public bool Equals(両向きのkmer p_左, 両向きのkmer p_右)
        {
            return p_左.A_順 == p_右.A_順 && p_左.A_逆 == p_右.A_逆;
        }

        /// <inheritdoc/>
        public int GetHashCode(両向きのkmer p_値)
        {
            // 逆の向きは順の向きから決まるので、順だけを混ぜればよい
            return (int)Get_ハッシュ(p_値.A_順);
        }

        #endregion
    }
}
