using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 出力のどの配列にも乗らないリードだけを、小さい k で別に組む
    /// </summary>
    /// <remarks>
    /// k とカットオフは深い所に合わせて決まるので、ずっと浅い分節はばらばらの短い断片になり、配列ごと落ちる。
    /// 組み終えた配列は変えず、残ったリードから組めた長い配列だけを足す。
    /// </remarks>
    internal static class LeftoverAssembler
    {
        #region 定数

        /// <summary>
        /// 残ったリードを組む k
        /// </summary>
        public const int C_k長 = 25;

        /// <summary>
        /// 残ったリードを組むときの k-mer の数の下限
        /// </summary>
        public const ulong C_カットオフ = 3UL;

        /// <summary>
        /// 足す配列の最短の長さ
        /// </summary>
        public const int C_足す最短 = 500;

        /// <summary>
        /// リードを使ったとみるための、出力の配列の最短の長さ (これより短い断片に乗るリードは残りとみる)
        /// </summary>
        public const int C_出力の最短 = 200;

        /// <summary>
        /// リードの k-mer のうち、出力にあるものがこの割合以上なら、使ったリードとみる
        /// </summary>
        public const double C_使ったとみる割合 = 0.2D;

        /// <summary>
        /// 組んだ配列の k-mer のうち、出力にあるものがこの割合以上なら、出力の写しとみて足さない
        /// </summary>
        public const double C_写しとみる割合 = 0.1D;

        /// <summary>
        /// 枝と泡を片付ける回数の上限
        /// </summary>
        public const int C_片付けの回数 = 3;

        /// <summary>
        /// 1 回しか出ない k-mer を除く門の位置の数 (128 MB)
        /// </summary>
        private const long C_門の位置数 = 1L << 29;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 出力に乗らないリードを組み、足す配列を長い順に返す
        /// </summary>
        /// <remarks>
        /// 組めた配列の合計が、出力の同じ長さ以上の配列の合計を超えるなら、宿主のゲノムが薄く混ざっているとみて 1 本も足さない
        /// (その中から分節を選び出す手がかりがなく、足すと本来の出力が埋もれる)。
        /// </remarks>
        /// <param name="p_出力群">組み終えた配列</param>
        /// <param name="p_対群">リードの対 (単独のリードは相方を空にする。2 回読む)</param>
        /// <param name="p_一時ディレクトリ">k-mer を数える置き場</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>組んだ結果</returns>
        public static 残りの組み立て Get_残りの組み立て(IReadOnlyList<string> p_出力群, IEnumerable<リードの対> p_対群, string p_一時ディレクトリ, int p_スレッド数)
        {
            HashSet<ulong> l_出力のkmer = new(KmerComparer.S_共通);
            foreach (var l_配列 in p_出力群.Where(static x => x.Length >= C_出力の最短))
            {
                l_出力のkmer.UnionWith(Get_kmer群(l_配列, null, 0));
            }

            if (l_出力のkmer.Count == 0)
            {
                return new 残りの組み立て([], 0L, 0L);
            }

            using var l_索引 = new TrustedKmerIndex(p_一時ディレクトリ, C_k長);
            var l_残った数 = V_数える_残った対(l_索引, l_出力のkmer, p_対群, p_スレッド数);
            if (l_残った数 == 0L)
            {
                return new 残りの組み立て([], 0L, 0L);
            }

            l_索引.V_適用_カットオフ(C_カットオフ);
            using var l_計測 = new StageTimer("leftover graph");
            var l_長さの上限 = p_出力群.Where(static x => x.Length >= C_足す最短).Sum(static x => (long)x.Length);
            var l_unitig群 = UnitigBuilder.Get_unitig群(l_索引);
            var l_足す群 = Get_足せる配列群(l_unitig群, l_出力のkmer);
            if (l_足す群.Sum(static x => (long)x.Length) <= l_長さの上限)
            {
                l_足す群 = Get_足せる配列群(Get_片付けたunitig群(l_unitig群, l_索引), l_出力のkmer);
            }

            var l_長さ = l_足す群.Sum(static x => (long)x.Length);
            return l_長さ > l_長さの上限 ? new 残りの組み立て([], l_残った数, l_長さ) : new 残りの組み立て(l_足す群, l_残った数, 0L);
        }

        /// <summary>
        /// 全ライブラリのリードの対を、クオリティと一緒に順に流す
        /// </summary>
        /// <param name="p_引数">ライブラリを持つ設定</param>
        /// <returns>リードの対</returns>
        public static IEnumerable<リードの対> Get_対群(Parameters p_引数)
        {
            for (var l_番 = 0; l_番 < p_引数.A_ライブラリ数; l_番++)
            {
                var (l_順パス, l_逆パス) = p_引数.A_ライブラリ群[l_番];
                var l_オフセット = p_引数.Get_Phredオフセット(l_番);
                var l_品質の下限 = l_オフセット + p_引数.A_クオリティカットオフ;
                using var l_順 = FastqReader.Get_クオリティつきリード列([(l_順パス, l_オフセット)]).GetEnumerator();
                using var l_逆 = (string.IsNullOrWhiteSpace(l_逆パス) ? [] : FastqReader.Get_クオリティつきリード列([(l_逆パス, l_オフセット)])).GetEnumerator();
                while (l_順.MoveNext())
                {
                    var (l_逆の配列, l_逆のクオリティ) = l_逆.MoveNext() ? (l_逆.Current.A_配列, l_逆.Current.A_クオリティ) : (string.Empty, string.Empty);
                    yield return new リードの対(l_順.Current.A_配列, l_順.Current.A_クオリティ, l_逆の配列, l_逆のクオリティ, l_品質の下限);
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 出力に乗らない対の k-mer だけを数える
        /// </summary>
        /// <remarks>
        /// 残ったリードの k-mer のほとんどは 1 回しか出ない読み誤りなので、1 回目に読むときに門へ印を付け、2 回目に 2 回以上出たものだけを数える。
        /// </remarks>
        /// <param name="p_索引">数える先</param>
        /// <param name="p_出力のkmer">出力の配列の k-mer</param>
        /// <param name="p_対群">リードの対 (2 回読む)</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>出力に乗らなかった対の数</returns>
        private static long V_数える_残った対(TrustedKmerIndex p_索引, HashSet<ulong> p_出力のkmer, IEnumerable<リードの対> p_対群, int p_スレッド数)
        {
            using var l_計測 = new StageTimer("leftover count");
            var l_門 = new SingletonKmerGate(C_門の位置数);
            var l_残り群 = Enumerable.Range(0, p_スレッド数).Select(static _ => new List<int>()).ToArray();
            ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * 64, p_対群.Select(static (x, y) => (A_対: x, A_番号: y)), (l_項目, l_ワーカー番号) =>
            {
                var l_対 = l_項目.A_対;
                if (Is使った(l_対.A_順リード, p_出力のkmer) || Is使った(l_対.A_逆リード, p_出力のkmer))
                {
                    return;
                }

                l_残り群[l_ワーカー番号].Add(l_項目.A_番号);
                foreach (var l_kmer in Get_対のkmer群(l_対))
                {
                    l_門.V_印(Get_ハッシュ(l_kmer));
                }
            });
            var l_残り = l_残り群.SelectMany(static x => x).ToHashSet();
            if (l_残り.Count == 0)
            {
                return 0L;
            }

            var l_束群 = Enumerable.Range(0, p_スレッド数).Select(_ => new KmerCountBatch(p_索引)).ToArray();
            ReadPipeline.V_実行(p_スレッド数, p_スレッド数 * 64, p_対群.Where((_, x) => l_残り.Contains(x)), (l_対, l_ワーカー番号) =>
            {
                foreach (var l_kmer in Get_対のkmer群(l_対))
                {
                    if (l_門.Is通す(Get_ハッシュ(l_kmer)))
                    {
                        l_束群[l_ワーカー番号].V_追加(0, l_kmer);
                    }
                }
            });
            foreach (var l_束 in l_束群)
            {
                l_束.V_吐き出し();
            }

            p_索引.V_数える_預かり_全部();
            return l_残り.Count;
        }

        /// <summary>
        /// 短い枝と泡を片付けながら unitig を組む
        /// </summary>
        /// <remarks>
        /// 残ったリードの大半は宿主の薄い断片で、長くなる見込みのない小片が k-mer の大半を占める。
        /// どこにも繋がらない短い小片を先に捨ててから、枝と、泡の浅い側を数回だけ除く。
        /// </remarks>
        /// <param name="p_unitig群">片付ける前の unitig 群</param>
        /// <param name="p_索引">残ったリードの k-mer (片付けたものはここから消える)</param>
        /// <returns>unitig 群</returns>
        private static List<string> Get_片付けたunitig群(List<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_unitig群 = p_unitig群;
            for (var l_回 = 0; l_回 < C_片付けの回数; l_回++)
            {
                HashSet<string> l_消す = [.. l_unitig群.Where(x => x.Length < C_足す最短 && Is孤立(x, p_索引))];
                var l_小片の数 = l_消す.Count;
                l_消す.UnionWith(TipClipper.Get_刈る枝(l_unitig群, p_索引).A_刈る枝.Select(UnitigBuilder.Get_正規向き));
                foreach (var (l_道1, l_道2, _) in BubblePopper.Get_泡の候補(l_unitig群, p_索引))
                {
                    var (l_浅い道, l_深い道) = TipClipper.Get_深さ(p_索引, l_道1, l_道1.Length) < TipClipper.Get_深さ(p_索引, l_道2, l_道2.Length) ? (l_道1, l_道2) : (l_道2, l_道1);
                    if (!l_消す.Contains(UnitigBuilder.Get_正規向き(l_深い道)))
                    {
                        _ = l_消す.Add(UnitigBuilder.Get_正規向き(l_浅い道));
                    }
                }

                foreach (var l_配列 in l_消す)
                {
                    TipClipper.V_除去_枝(p_索引, l_配列);
                }

                if (l_消す.Count == l_小片の数)
                {
                    return [.. l_unitig群.Where(x => !l_消す.Contains(x))];
                }

                l_unitig群 = UnitigBuilder.Get_unitig群(p_索引);
            }

            return l_unitig群;
        }

        /// <summary>
        /// 足せる長さがあり、出力の写しでない配列を、長い順に返す
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_出力のkmer">出力の配列の k-mer</param>
        /// <returns>配列群</returns>
        private static List<string> Get_足せる配列群(List<string> p_unitig群, HashSet<ulong> p_出力のkmer)
        {
            return [.. PalindromeCutter.Get_半分にした配列群(p_unitig群, out _)
                .Where(x => x.Length >= C_足す最短 && Get_ある割合(x, p_出力のkmer) < C_写しとみる割合)
                .OrderByDescending(static x => x.Length)
                .ThenBy(static x => x, StringComparer.Ordinal),];
        }

        /// <summary>
        /// どの unitig にも繋がっていないか
        /// </summary>
        /// <param name="p_unitig">unitig</param>
        /// <param name="p_索引">k-mer</param>
        /// <returns>繋がっていなければ真</returns>
        private static bool Is孤立(string p_unitig, TrustedKmerIndex p_索引)
        {
            var l_塩基列 = Util.V_変換_塩基列(p_unitig);
            return p_索引.Get_入次数(l_塩基列.AsSpan(0, C_k長)) == 0 && p_索引.Get_出次数(l_塩基列.AsSpan(l_塩基列.Length - C_k長)) == 0;
        }

        /// <summary>
        /// リードが出力の配列に乗るか
        /// </summary>
        /// <param name="p_リード">リード</param>
        /// <param name="p_出力のkmer">出力の配列の k-mer</param>
        /// <returns>乗るなら真</returns>
        private static bool Is使った(string p_リード, HashSet<ulong> p_出力のkmer)
        {
            return Get_ある割合(p_リード, p_出力のkmer) >= C_使ったとみる割合;
        }

        /// <summary>
        /// 配列の k-mer のうち、出力にあるものの割合
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_出力のkmer">出力の配列の k-mer</param>
        /// <returns>割合 (k-mer が取れなければ 0)</returns>
        private static double Get_ある割合(string p_配列, HashSet<ulong> p_出力のkmer)
        {
            var l_kmer群 = Get_kmer群(p_配列, null, 0);
            var l_ある数 = 0;
            foreach (var l_kmer in l_kmer群)
            {
                l_ある数 += p_出力のkmer.Contains(l_kmer) ? 1 : 0;
            }

            return l_kmer群.Count == 0 ? 0D : (double)l_ある数 / l_kmer群.Count;
        }

        /// <summary>
        /// 対の k-mer (正規形の値) を返す (クオリティの低い塩基をまたぐ k-mer は除く)
        /// </summary>
        /// <param name="p_対">リードの対</param>
        /// <returns>k-mer の値</returns>
        private static List<ulong> Get_対のkmer群(リードの対 p_対)
        {
            var l_結果 = Get_kmer群(p_対.A_順リード, p_対.A_順クオリティ, p_対.A_品質の下限);
            l_結果.AddRange(Get_kmer群(p_対.A_逆リード, p_対.A_逆クオリティ, p_対.A_品質の下限));
            return l_結果;
        }

        /// <summary>
        /// 配列の k-mer (正規形の値) を返す
        /// </summary>
        /// <remarks>
        /// k が 32 以下なので 64 bit に収まる。値は RollingKmer の下位と同じ (A・C・G・T を 0〜3 で詰め、順と逆相補の小さいほう)。
        /// </remarks>
        /// <param name="p_配列">配列</param>
        /// <param name="p_クオリティ">クオリティ (見ないなら null)</param>
        /// <param name="p_品質の下限">クオリティの文字の下限</param>
        /// <returns>k-mer の値</returns>
        internal static List<ulong> Get_kmer群(string p_配列, string? p_クオリティ, int p_品質の下限)
        {
            const ulong l_マスク = (1UL << (2 * C_k長)) - 1UL;
            List<ulong> l_結果 = new(Math.Max(0, p_配列.Length - C_k長 + 1));
            var (l_順, l_逆, l_続いた数) = (0UL, 0UL, 0);
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_ID = p_クオリティ is not null && p_クオリティ[l_位置] < p_品質の下限 ? Consts.無効な塩基 : Util.Get_塩基ID(p_配列[l_位置]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                var l_値 = (ulong)(l_ID - Consts.塩基ID.A);
                l_順 = ((l_順 << 2) | l_値) & l_マスク;
                l_逆 = (l_逆 >> 2) | ((l_値 ^ 3UL) << (2 * (C_k長 - 1)));
                if (++l_続いた数 >= C_k長)
                {
                    l_結果.Add(Math.Min(l_順, l_逆));
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 門に印を付けるためのハッシュ
        /// </summary>
        /// <param name="p_kmer">k-mer の値</param>
        /// <returns>ハッシュ</returns>
        private static ulong Get_ハッシュ(ulong p_kmer)
        {
            var l_値 = (p_kmer ^ (p_kmer >> 30)) * 0xBF58_476D_1CE4_E5B9UL;
            l_値 = (l_値 ^ (l_値 >> 27)) * 0x94D0_49BB_1331_11EBUL;
            return l_値 ^ (l_値 >> 31);
        }

        #endregion
    }
}
