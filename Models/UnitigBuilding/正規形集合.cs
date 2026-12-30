using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 逆相補を同一視して k-mer を覚える集合
    /// </summary>
    /// <remarks>
    /// 覚えるのは複数のスレッドから同時に行ってよい。調べるのは、覚え終えてから行う。
    /// </remarks>
    /// <param name="p_k長">k 長</param>
    internal sealed class 正規形集合(int p_k長)
    {
        #region 定数

        /// <summary>
        /// 64 塩基までの表を分ける数 (2 の累乗)
        /// </summary>
        private const int C_分ける数 = 64;

        #endregion

        #region 内部変数

        /// <summary>
        /// 小 (同時に覚えられるよう、ハッシュの値で分けておく)
        /// </summary>
        private readonly HashSet<UInt128>[]? _小 = p_k長 <= 64 ? [.. Enumerable.Range(0, C_分ける数).Select(static _ => new HashSet<UInt128>(KmerComparer.S_共通))] : null;

        /// <summary>
        /// 長
        /// </summary>
        private readonly HashSet<(UInt128 A_上位, UInt128 A_下位)>? _長 = p_k長 is > 64 and <= TrustedKmerIndex.C_パック値のk上限 ? [] : null;

        /// <summary>
        /// 大
        /// </summary>
        private readonly HashSet<KmerKey>? _大 = p_k長 > TrustedKmerIndex.C_パック値のk上限 ? [] : null;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 訪問済みとして正規形を覚える
        /// </summary>
        /// <param name="p_正規形">k-mer の正規形</param>
        public void V_追加(UInt128 p_正規形)
        {
            var l_表 = Get_表(this._小!, p_正規形);
            lock (l_表)
            {
                _ = l_表.Add(p_正規形);
            }
        }

        /// <summary>
        /// 訪問済みとして k-mer を覚える
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        public void V_追加(ReadOnlySpan<byte> p_kmer)
        {
            if (this._小 is not null)
            {
                this.V_追加(KmerPacking.Get_正規化パック(p_kmer));
                return;
            }

            if (this._長 is { } l_長)
            {
                var l_正規形 = TrustedKmerIndex.Get_正規形_長(p_kmer);
                lock (l_長)
                {
                    _ = l_長.Add(l_正規形);
                }

                return;
            }

            var l_鍵 = KmerKey.Get_正規形(p_kmer);
            lock (this._大!)
            {
                _ = this._大.Add(l_鍵);
            }
        }

        /// <summary>
        /// 既に訪問済みか (64 塩基まで)
        /// </summary>
        /// <param name="p_正規形">k-mer の正規形</param>
        /// <returns>訪問済みなら true</returns>
        public bool Haskmer(UInt128 p_正規形)
        {
            return Get_表(this._小!, p_正規形).Contains(p_正規形);
        }

        /// <summary>
        /// 既に訪問済みか
        /// </summary>
        /// <param name="p_kmer">塩基 ID 列</param>
        /// <returns>訪問済みなら true</returns>
        public bool Haskmer(ReadOnlySpan<byte> p_kmer)
        {
            return this._小 is not null ? this.Haskmer(KmerPacking.Get_正規化パック(p_kmer)) : this._長 is { } l_長 ? l_長.Contains(TrustedKmerIndex.Get_正規形_長(p_kmer)) : this._大!.Contains(KmerKey.Get_正規形(p_kmer));
        }

        /// <summary>
        /// 2 つの k-mer が、逆相補を同一視して同じ座位を指すか
        /// </summary>
        /// <param name="p_左">比較する k-mer の片方</param>
        /// <param name="p_右">比較する k-mer のもう片方</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>同じ座位を指すなら true</returns>
        public static bool Is同一座位(ReadOnlySpan<byte> p_左, ReadOnlySpan<byte> p_右, int p_k長)
        {
            return p_k長 <= 64 ? KmerPacking.Get_正規化パック(p_左) == KmerPacking.Get_正規化パック(p_右) : p_k長 <= TrustedKmerIndex.C_パック値のk上限 ? TrustedKmerIndex.Get_正規形_長(p_左) == TrustedKmerIndex.Get_正規形_長(p_右) : KmerKey.Get_正規形(p_左).Equals(KmerKey.Get_正規形(p_右));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 値を置く表
        /// </summary>
        /// <param name="p_表群">分けた表</param>
        /// <param name="p_正規形">k-mer の正規形</param>
        /// <returns>表</returns>
        private static HashSet<UInt128> Get_表(HashSet<UInt128>[] p_表群, UInt128 p_正規形)
        {
            // 表の中の位置には下の桁が使われるので、分けるのには上の桁を使う
            return p_表群[(int)((uint)KmerComparer.S_共通.GetHashCode(p_正規形) >> 26)];
        }

        #endregion
    }
}
