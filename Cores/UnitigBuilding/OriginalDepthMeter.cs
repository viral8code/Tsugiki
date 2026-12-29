using System.Collections;
using System.Collections.Concurrent;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 少数の配列の深さ (k-mer の出現回数の中央値) を、間引く前の元のリードで数え直す
    /// </summary>
    /// <remarks>
    /// 間引きはリードの k-mer の中央値で残すリードを選ぶので、浅い所では誤りを含むリードが残りやすく、
    /// 間引いた後の索引では、誤りの枝と本道の深さの比が本来より 1 に近づく (slur09 のホモポリマーの泡で 0.38 が 0.76 になった)。
    /// 枝や泡を消すかどうかを深さの比で決めるときは、候補の k-mer だけを元のリードで数え直す。
    /// 鎖ごとにも数える。GGC の後やホモポリマーの後の読み誤りは片方の鎖のリードにだけ出るので、本物の違い (両鎖に出る) と見分けられる。
    /// 元のリードを渡さなければ、索引の出現回数を使う (鎖ごとの値は分からない)。
    /// </remarks>
    internal sealed class OriginalDepthMeter
    {
        #region 定数

        /// <summary>
        /// ハッシュ値を 1 塩基進めるときの倍数 (奇数)
        /// </summary>
        private const ulong C_進める倍数 = 0x9E37_79B9_7F4A_7C15UL;

        /// <summary>
        /// 候補かもしれない値を先に絞るビット表の大きさの下限 (2 の何乗ビットか)
        /// </summary>
        private const int C_絞る表のビットの下限 = 20;

        /// <summary>
        /// 候補かもしれない値を先に絞るビット表の大きさの上限 (2 の何乗ビットか。2^27 ビットは 16 MB)
        /// </summary>
        private const int C_絞る表のビットの上限 = 27;

        /// <summary>
        /// 絞る表のビット数を、候補の数の何倍以上にするか
        /// </summary>
        private const int C_絞る表の倍率 = 16;

        /// <summary>
        /// 一度に 1 つのスレッドへ渡すリードの数
        /// </summary>
        private const int C_まとめる数 = 4_096;

        /// <summary>
        /// 塩基ごとの、ハッシュ値に足す値 (A・C・G・T の順)
        /// </summary>
        private static readonly ulong[] S_塩基の値 = [0xBF58_476D_1CE4_E5B9UL, 0x94D0_49BB_1331_11EBUL, 0xD6E8_FEB8_6659_FD93UL, 0xA076_1D64_78BD_642FUL,];

        #endregion

        #region 内部変数

        /// <summary>
        /// 信頼できる k-mer 集合
        /// </summary>
        private readonly TrustedKmerIndex _索引;

        /// <summary>
        /// 元のリードのファイル (なければ索引の出現回数を使う)
        /// </summary>
        private readonly string[] _パス群;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 深さの測り方を決める
        /// </summary>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <param name="p_パス群">元のリードのファイル (空なら索引の出現回数を使う)</param>
        public OriginalDepthMeter(TrustedKmerIndex p_索引, IEnumerable<string> p_パス群)
        {
            this._索引 = p_索引;
            this._パス群 = [.. p_パス群];
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列ごとの深さを測る
        /// </summary>
        /// <param name="p_配列群">配列 (k 以上の長さ)</param>
        /// <returns>配列ごとの、k-mer の出現回数の中央値 (鎖ごとの値は、リードで数えたときだけ)</returns>
        public 鎖ごとの深さ[] Get_深さ群(IReadOnlyList<string> p_配列群)
        {
            if (this._パス群.Length == 0 || p_配列群.Count == 0)
            {
                return [.. p_配列群.Select(x => new 鎖ごとの深さ(TipClipper.Get_深さ(this._索引, x, x.Length), null, null))];
            }

            var l_k長 = this._索引.A_k長;
            Dictionary<string, int> l_番号 = new(StringComparer.Ordinal);
            // k-mer 全体のハッシュ値で引く。値が重なることはほとんどないが、重なっても取り違えないよう、当たったら文字列で確かめる
            Dictionary<ulong, List<(string A_kmer, int A_番号, bool A_Is逆)>> l_候補 = [];
            foreach (var l_配列 in p_配列群)
            {
                for (var l_位置 = 0; l_位置 + l_k長 <= l_配列.Length; l_位置++)
                {
                    var l_kmer = l_配列.Substring(l_位置, l_k長);
                    var l_正規 = UnitigBuilder.Get_正規向き(l_kmer);
                    if (l_番号.ContainsKey(l_正規))
                    {
                        continue;
                    }

                    var l_新しい番号 = l_番号.Count;
                    l_番号[l_正規] = l_新しい番号;
                    // 鎖は、正規向きの k-mer の向きで数える (回文の k-mer は順の鎖にだけ数える)
                    foreach (var (l_向き, l_Is逆) in new[] { (l_正規, false), (Util.V_逆相補(l_正規), true), }.DistinctBy(x => x.Item1, StringComparer.Ordinal))
                    {
                        if (Get_ハッシュ値(l_向き) is not { } l_値)
                        {
                            continue;
                        }

                        if (!l_候補.TryGetValue(l_値, out var l_一覧))
                        {
                            l_一覧 = new(1);
                            l_候補[l_値] = l_一覧;
                        }

                        l_一覧.Add((l_向き, l_新しい番号, l_Is逆));
                    }
                }
            }

            var l_順の回数 = new long[l_番号.Count];
            var l_逆の回数 = new long[l_番号.Count];
            // 窓から出る塩基の分を引くための、塩基ごとの値 × 倍数の k 乗
            var l_出る値 = S_塩基の値.Select(x => unchecked(x * Get_累乗(C_進める倍数, l_k長))).ToArray();
            var l_ビット = C_絞る表のビットの下限;
            while (l_ビット < C_絞る表のビットの上限 && (1L << l_ビット) < (long)C_絞る表の倍率 * l_候補.Count)
            {
                l_ビット++;
            }

            var l_絞る表 = new BitArray(1 << l_ビット);
            foreach (var l_値 in l_候補.Keys)
            {
                l_絞る表[Get_絞る値(l_値, l_ビット)] = true;
            }

            // リードを束にして並列に数え、スレッドごとの回数を最後に足す (回数なので、順によらず同じになる)。束を先読みして溜めないよう、1 つずつ渡す
            _ = Parallel.ForEach(
                Partitioner.Create(FastqReader.Get_生リード列(this._パス群).Chunk(C_まとめる数), EnumerablePartitionerOptions.NoBuffering),
                new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) },
                () => (A_順: new long[l_番号.Count], A_逆: new long[l_番号.Count]),
                (l_束, _, l_回数) =>
                {
                    foreach (var l_リード in l_束)
                    {
                        V_数える_リード(l_リード, l_回数.A_順, l_回数.A_逆);
                    }

                    return l_回数;
                },
                l_回数 =>
                {
                    lock (l_番号)
                    {
                        for (var l_番 = 0; l_番 < l_順の回数.Length; l_番++)
                        {
                            l_順の回数[l_番] += l_回数.A_順[l_番];
                            l_逆の回数[l_番] += l_回数.A_逆[l_番];
                        }
                    }
                });

            return [.. p_配列群.Select(x => Get_鎖ごとの深さ(x, l_k長, l_番号, l_順の回数, l_逆の回数))];

            void V_数える_リード(string p_リード, long[] p_順, long[] p_逆)
            {
                var l_値 = 0UL;
                var l_続いた数 = 0;
                for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
                {
                    var l_ID = Util.Get_塩基ID(p_リード[l_位置]);
                    if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                    {
                        (l_値, l_続いた数) = (0UL, 0);
                        continue;
                    }

                    l_値 = unchecked((l_値 * C_進める倍数) + S_塩基の値[l_ID - 1]);
                    l_続いた数++;
                    var l_開始 = l_位置 - l_k長 + 1;
                    if (l_続いた数 > l_k長)
                    {
                        l_値 = unchecked(l_値 - l_出る値[Util.Get_塩基ID(p_リード[l_開始 - 1]) - 1]);
                    }

                    if (l_続いた数 < l_k長 || !l_絞る表[Get_絞る値(l_値, l_ビット)] || !l_候補.TryGetValue(l_値, out var l_一覧))
                    {
                        continue;
                    }

                    var l_部分 = p_リード.AsSpan(l_開始, l_k長);
                    foreach (var (l_kmer, l_番号の値, l_Is逆) in l_一覧)
                    {
                        if (l_部分.SequenceEqual(l_kmer))
                        {
                            (l_Is逆 ? p_逆 : p_順)[l_番号の値]++;
                            break;
                        }
                    }
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ハッシュ値を、絞る表の位置にする
        /// </summary>
        /// <param name="p_値">ハッシュ値</param>
        /// <param name="p_ビット">絞る表の大きさ (2 の何乗ビットか)</param>
        /// <returns>位置</returns>
        private static int Get_絞る値(ulong p_値, int p_ビット)
        {
            return (int)(unchecked((p_値 ^ (p_値 >> 32)) * C_進める倍数) >> (64 - p_ビット));
        }

        /// <summary>
        /// k-mer 全体のハッシュ値 (リードの上で 1 塩基ずつずらして求める値と同じ)
        /// </summary>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>ハッシュ値 (A/C/G/T 以外を含めば null)</returns>
        private static ulong? Get_ハッシュ値(string p_kmer)
        {
            var l_値 = 0UL;
            foreach (var l_塩基 in p_kmer)
            {
                var l_ID = Util.Get_塩基ID(l_塩基);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    return null;
                }

                l_値 = unchecked((l_値 * C_進める倍数) + S_塩基の値[l_ID - 1]);
            }

            return l_値;
        }

        /// <summary>
        /// 2 の 64 乗を法とする累乗
        /// </summary>
        /// <param name="p_値">元の値</param>
        /// <param name="p_回数">掛ける回数</param>
        /// <returns>累乗</returns>
        private static ulong Get_累乗(ulong p_値, int p_回数)
        {
            var l_結果 = 1UL;
            for (var l_回 = 0; l_回 < p_回数; l_回++)
            {
                l_結果 = unchecked(l_結果 * p_値);
            }

            return l_結果;
        }

        /// <summary>
        /// 配列の k-mer の出現回数の中央値を、両鎖の合計と、配列の向きで見た鎖ごとに求める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_番号">正規向きの k-mer → 番号</param>
        /// <param name="p_順の回数">番号ごとの、正規向きで読んだ回数</param>
        /// <param name="p_逆の回数">番号ごとの、逆相補で読んだ回数</param>
        /// <returns>鎖ごとの深さ</returns>
        private static 鎖ごとの深さ Get_鎖ごとの深さ(string p_配列, int p_k長, Dictionary<string, int> p_番号, long[] p_順の回数, long[] p_逆の回数)
        {
            List<long> l_合計 = [];
            List<long> l_順 = [];
            List<long> l_逆 = [];
            for (var l_位置 = 0; l_位置 + p_k長 <= p_配列.Length; l_位置++)
            {
                var l_kmer = p_配列.Substring(l_位置, p_k長);
                var l_正規 = UnitigBuilder.Get_正規向き(l_kmer);
                var l_番号 = p_番号[l_正規];
                var l_Is同じ向き = string.Equals(l_kmer, l_正規, StringComparison.Ordinal);
                var (l_こちら, l_向こう) = l_Is同じ向き ? (p_順の回数[l_番号], p_逆の回数[l_番号]) : (p_逆の回数[l_番号], p_順の回数[l_番号]);
                l_合計.Add(l_こちら + l_向こう);
                l_順.Add(l_こちら);
                l_逆.Add(l_向こう);
            }

            return new 鎖ごとの深さ(Get_中央値(l_合計), Get_中央値(l_順), Get_中央値(l_逆));
        }

        /// <summary>
        /// 中央値
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値 (値がなければ 0)</returns>
        private static double Get_中央値(List<long> p_値群)
        {
            if (p_値群.Count == 0)
            {
                return 0D;
            }

            p_値群.Sort();
            return p_値群[p_値群.Count / 2];
        }

        #endregion
    }
}
