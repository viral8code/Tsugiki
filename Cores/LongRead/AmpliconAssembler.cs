using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// タイル状のアンプリコン (ARTIC など) を丸ごと読んだ長いリードから組み立てる
    /// </summary>
    /// <remarks>
    /// 1 本のリードは 1 つのアンプリコンで終わり、隣とは数十から百塩基しか重ならないので、リードを延ばす組み方は使えない。
    /// そこで、全長が揃うリードをまとめてアンプリコンごとの配列を作り、隣どうしの端の重なりで繋いでから、
    /// プライマーの部分を除いたリードで磨く。挿入を読んだリードが足りない所では切る (N で埋めない)。
    /// 近い株の混ざりは分けず、多い方の塩基になる。
    /// </remarks>
    internal static class AmpliconAssembler
    {
        #region 定数

        /// <summary>
        /// 使うリードの長さの下限
        /// </summary>
        public const int C_リードの長さの下限 = 200;

        /// <summary>
        /// アンプリコンとして配列を作るのに要る、全長が揃うリードの数
        /// </summary>
        private const int C_アンプリコンのリードの下限 = 5;

        /// <summary>
        /// 種にするリードに要る、深さの目安
        /// </summary>
        private const int C_種の深さの下限 = 3;

        /// <summary>
        /// アンプリコンの配列を作るのに使うリードの数の上限
        /// </summary>
        private const int C_作るリードの数 = 60;

        /// <summary>
        /// 全長が揃うとみなす、当たらない長さの上限の下限と、長さに対する割合
        /// </summary>
        private const int C_揃わない長さ = 80;

        /// <summary>
        /// 全長が揃うとみなす、当たらない長さの割合
        /// </summary>
        private const double C_揃わない割合 = 0.15D;

        /// <summary>
        /// 同じ分子の写しとみなす、長さの比の上限
        /// </summary>
        private const double C_長さの比の上限 = 1.5D;

        /// <summary>
        /// 繋ぐ相手を 1 つに決める、リードの数の比
        /// </summary>
        private const int C_桁違いの比 = 5;

        /// <summary>
        /// 繋がらない短い配列を副産物とみなす、長い配列に当たる部分の割合
        /// </summary>
        private const double C_副産物とみなす割合 = 0.5D;

        /// <summary>
        /// ほかの配列で説明できるとみなす、当たっている部分の割合
        /// </summary>
        private const double C_説明できる割合 = 0.85D;

        /// <summary>
        /// 重なりを探す、端からの長さ
        /// </summary>
        private const int C_重なりを探す長さ = 300;

        /// <summary>
        /// 重なりの候補にする、分け合う k-mer の長さ
        /// </summary>
        private const int C_重なりのk長 = 11;

        /// <summary>
        /// 繋ぐのに要る重なりの長さ
        /// </summary>
        private const int C_重なりの下限 = 20;

        /// <summary>
        /// これより短い重なりは、違いがないものだけを繋ぐ
        /// </summary>
        private const int C_違いを許す重なり = 30;

        /// <summary>
        /// 繋ぐのに要る、重なりの一致の割合
        /// </summary>
        private const double C_重なりの一致の割合 = 0.92D;

        /// <summary>
        /// プライマーがある配列で、重なりの外にはみ出してよい長さ
        /// </summary>
        private const int C_はみ出しの上限 = 30;

        /// <summary>
        /// プライマーがない (バーコードなどが残る) 配列で、重なりの外にはみ出してよい長さ
        /// </summary>
        private const int C_残りがあるときのはみ出し = 100;

        /// <summary>
        /// プライマーが見つからない端で、挿入を読んだとみなさずに落とす長さ
        /// </summary>
        private const int C_見つからない端を落とす長さ = 40;

        /// <summary>
        /// プライマーがあるとみなす、見つかった端の割合の下限
        /// </summary>
        private const double C_見つかる割合の下限 = 0.3D;

        /// <summary>
        /// 磨きに使う深さの上限
        /// </summary>
        private const int C_磨きの深さ = 200;

        /// <summary>
        /// 磨きの回数
        /// </summary>
        private const int C_磨きの回数 = 4;

        /// <summary>
        /// 配列に残すのに要る、挿入を読んだリードの深さ
        /// </summary>
        private const int C_挿入の深さの下限 = 5;

        /// <summary>
        /// 書き出す配列の長さの下限
        /// </summary>
        private const int C_配列の長さの下限 = 100;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列を長い順に返す
        /// </summary>
        /// <param name="p_リード群">リードの符号の列</param>
        /// <param name="p_プライマー群">プライマー (なければ空)</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>配列 (どれも断片とする)</returns>
        public static List<形を決めた配列> Get_配列群(IReadOnlyList<byte[]> p_リード群, IReadOnlyList<プライマー> p_プライマー群, int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            List<切ったリード> l_切った;
            bool l_Isプライマー;
            using (new StageTimer("amplicon primer trimming"))
            {
                (l_切った, l_Isプライマー) = Get_切ったリード群(p_リード群, p_プライマー群, l_並列);
            }

            List<(byte[] A_配列, int A_数)> l_アンプリコン群;
            using (new StageTimer("amplicon clustering"))
            {
                l_アンプリコン群 = Get_アンプリコン群(l_切った, p_スレッド数, l_並列);
            }

            List<byte[]> l_繋いだ;
            using (new StageTimer("amplicon joining"))
            {
                l_繋いだ = Get_繋いだ配列群(l_アンプリコン群, l_Isプライマー ? C_はみ出しの上限 : C_残りがあるときのはみ出し);
            }

            using (new StageTimer("amplicon polishing"))
            {
                return Get_磨いた配列群(l_繋いだ, l_切った, l_並列);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// プライマーを探して、まとめるのに使う範囲 (プライマーを含む) と、塩基を決めるのに使う範囲 (挿入) に切る
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_プライマー群">プライマー</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>切ったリードと、プライマーが見つかったか</returns>
        private static (List<切ったリード> A_リード群, bool A_Isプライマー) Get_切ったリード群(IReadOnlyList<byte[]> p_リード群, IReadOnlyList<プライマー> p_プライマー群, ParallelOptions p_並列)
        {
            var l_素のまま = p_リード群.Select(static x => new 切ったリード(x, x, false, 0)).ToList();
            if (p_プライマー群.Count == 0)
            {
                return (l_素のまま, false);
            }

            var l_trimmer = new PrimerTrimmer(p_プライマー群);
            var l_端群 = new ((int A_始まり, int A_終わり, int A_向き)? A_左, (int A_始まり, int A_終わり, int A_向き)? A_右)[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, p_並列, x => l_端群[x] = (l_trimmer.Get_プライマー(p_リード群[x]), l_trimmer.Get_プライマー(LongSequence.Get_逆相補(p_リード群[x]))));
            var l_見つかった = l_端群.Sum(static x => (x.A_左 is null ? 0 : 1) + (x.A_右 is null ? 0 : 1));
            var l_割合 = l_見つかった / Math.Max(1D, 2D * p_リード群.Count);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] プライマー {p_プライマー群.Count} 本: リードの端の {l_割合:P1} で見つかった"));
            if (l_割合 < C_見つかる割合の下限)
            {
                const string C_文 = "[Warning] プライマーがほとんど見つからないので、除いてあるリードとみなしてそのまま使う (プライマーの組が違う可能性もある)";
                Logger.V_出力_そのまま(C_文);
                Logger.V_出力_画面だけ(C_文);
                return (l_素のまま, false);
            }

            List<切ったリード> l_結果 = new(p_リード群.Count);
            for (var l_番 = 0; l_番 < p_リード群.Count; l_番++)
            {
                var l_リード = p_リード群[l_番];
                var (l_左, l_右) = l_端群[l_番];
                var l_外開始 = l_左?.A_始まり ?? 0;
                var l_外終了 = l_リード.Length - (l_右?.A_始まり ?? 0);
                var l_内開始 = l_左?.A_終わり ?? C_見つからない端を落とす長さ;
                var l_内終了 = l_リード.Length - (l_右?.A_終わり ?? C_見つからない端を落とす長さ);
                if (l_内終了 <= l_内開始 || l_外終了 - l_外開始 < C_リードの長さの下限)
                {
                    continue;
                }

                // 3' 端は逆相補で探したので、そこの RIGHT (-1) はリードが順向きであることを表す
                var l_向き = (l_左?.A_向き ?? 0) - (l_右?.A_向き ?? 0);
                l_結果.Add(new 切ったリード(l_リード[l_外開始..l_外終了], l_リード[l_内開始..l_内終了], l_左 is not null && l_右 is not null, Math.Sign(l_向き)));
            }

            return (l_結果, true);
        }

        /// <summary>
        /// 全長が揃うリードをまとめて、アンプリコンごとの配列を作る
        /// </summary>
        /// <param name="p_リード群">切ったリード</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>配列と、全長が揃うリードの数</returns>
        private static List<(byte[] A_配列, int A_数)> Get_アンプリコン群(List<切ったリード> p_リード群, int p_スレッド数, ParallelOptions p_並列)
        {
            var l_集まり = new LongReadSet([.. p_リード群.Select(static x => x.A_外)], p_スレッド数);
            var l_説明済み = new bool[p_リード群.Count];
            var l_順 = Enumerable.Range(0, p_リード群.Count)
                .OrderByDescending(x => p_リード群[x].A_Is両端)
                .ThenBy(static x => Get_擬似乱数(x));
            List<(byte[] A_配列, int A_数)> l_結果 = [];
            List<(MinimizerIndex A_索引, int A_長さ)> l_索引群 = [];
            foreach (var l_種 in l_順)
            {
                if (l_説明済み[l_種] || l_集まり.A_深さ群[l_種] < C_種の深さの下限)
                {
                    continue;
                }

                l_説明済み[l_種] = true;
                // 出来た配列で大半を説明できるリード (アンプリコンどうしが繋がったものなど) は種にしない。
                // ずっと長い配列は数えない (折り返しなどの人工の分子が先に出来ても、元のアンプリコンは作る)
                var l_種の長さ = l_集まり.A_リード群[l_種].Length;
                if (Get_覆う割合(l_索引群.Where(x => x.A_長さ <= C_長さの比の上限 * l_種の長さ).Select(static x => x.A_索引), l_集まり.A_リード群[l_種]) >= C_説明できる割合)
                {
                    continue;
                }

                var l_仲間 = Get_全長が揃うリード(l_集まり, l_集まり.A_リード群[l_種]);
                if (l_仲間.Count < C_アンプリコンのリードの下限)
                {
                    continue;
                }

                var l_選んだ = Enumerable.Range(0, Math.Min(C_作るリードの数, l_仲間.Count))
                    .Select(x => l_集まり.A_リード群[l_仲間[(int)((long)x * l_仲間.Count / Math.Min(C_作るリードの数, l_仲間.Count))]])
                    .ToList();
                var l_配列 = Get_磨いた配列(l_集まり.A_リード群[l_種], l_選んだ, p_並列);
                var l_当たり群 = l_集まり.Get_当たり群(l_配列);
                var l_数 = 0;
                for (var l_番 = 0; l_番 < l_当たり群.Length; l_番++)
                {
                    if (l_当たり群[l_番].Count == 0)
                    {
                        continue;
                    }

                    var l_当たり = l_当たり群[l_番][0];
                    if (Is全長が揃う(l_当たり, l_配列.Length))
                    {
                        l_数++;
                        l_説明済み[l_番] = true;
                    }
                    else if (l_当たり.A_リード終了 - l_当たり.A_リード開始 >= l_当たり.A_リード長 / 2 && l_配列.Length <= C_長さの比の上限 * l_当たり.A_リード長)
                    {
                        l_説明済み[l_番] = true;
                    }
                }

                foreach (var l_番 in l_仲間)
                {
                    l_説明済み[l_番] = true;
                }

                if (l_数 >= C_アンプリコンのリードの下限)
                {
                    l_結果.Add((l_配列, l_数));
                    l_索引群.Add((new MinimizerIndex(l_配列), l_配列.Length));
                }
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] アンプリコンとみた配列 {l_結果.Count:N0} 本 (全長が揃うリードの数の中央値 {Get_中央値(l_結果.Select(static x => x.A_数)):N0})"));
            return l_結果;
        }

        /// <summary>
        /// 対象と全長が揃うリードの番号
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_対象">対象の配列</param>
        /// <returns>番号</returns>
        private static List<int> Get_全長が揃うリード(LongReadSet p_集まり, byte[] p_対象)
        {
            var l_当たり群 = p_集まり.Get_当たり群(p_対象);
            return [.. Enumerable.Range(0, l_当たり群.Length).Where(x => l_当たり群[x].Count > 0 && Is全長が揃う(l_当たり群[x][0], p_対象.Length))];
        }

        /// <summary>
        /// 当たりが、対象とリードの両方のほぼ全長にわたるか
        /// </summary>
        /// <param name="p_当たり">当たり</param>
        /// <param name="p_対象の長さ">対象の長さ</param>
        /// <returns>揃えば真</returns>
        private static bool Is全長が揃う(ReadMapping p_当たり, int p_対象の長さ)
        {
            return p_対象の長さ - (p_当たり.A_対象終了 - p_当たり.A_対象開始) <= Math.Max(C_揃わない長さ, C_揃わない割合 * p_対象の長さ)
                && p_当たり.A_リード長 - (p_当たり.A_リード終了 - p_当たり.A_リード開始) <= Math.Max(C_揃わない長さ, C_揃わない割合 * p_当たり.A_リード長);
        }

        /// <summary>
        /// 列のうち、どれかの配列に当たっている部分の割合
        /// </summary>
        /// <param name="p_索引群">配列の索引</param>
        /// <param name="p_列">調べる列</param>
        /// <returns>割合</returns>
        private static double Get_覆う割合(IEnumerable<MinimizerIndex> p_索引群, byte[] p_列)
        {
            var l_目印 = Minimizer.Get_目印群(p_列);
            var l_覆い = new bool[p_列.Length];
            foreach (var l_索引 in p_索引群)
            {
                foreach (var l_当たり in l_索引.Get_当たり群(0, l_目印, p_列.Length))
                {
                    var l_始まり = l_当たり.A_Is逆 ? p_列.Length - l_当たり.A_リード終了 : l_当たり.A_リード開始;
                    l_覆い.AsSpan(l_始まり, l_当たり.A_リード終了 - l_当たり.A_リード開始).Fill(true);
                }
            }

            return l_覆い.Count(static x => x) / (double)Math.Max(1, p_列.Length);
        }

        /// <summary>
        /// リードを並べて、下書きを多数決で繰り返し磨く
        /// </summary>
        /// <param name="p_下書き">下書きの配列</param>
        /// <param name="p_リード群">当てるリード (向きは問わない)</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>磨いた配列</returns>
        private static byte[] Get_磨いた配列(byte[] p_下書き, IReadOnlyList<byte[]> p_リード群, ParallelOptions p_並列)
        {
            var l_目印群 = p_リード群.Select(static x => Minimizer.Get_目印群(x)).ToList();
            var l_配列 = p_下書き;
            for (var l_回 = 0; l_回 < C_磨きの回数; l_回++)
            {
                var (l_次, l_置き換えた数) = ConsensusPolisher.Get_磨いた配列(l_配列, Get_並び群(l_配列, p_リード群, l_目印群, p_並列));
                l_配列 = l_次;
                if (l_置き換えた数 == 0)
                {
                    break;
                }
            }

            return ConsensusPolisher.Get_連続を直した配列(l_配列, Get_並び群(l_配列, p_リード群, l_目印群, p_並列)).A_配列;
        }

        /// <summary>
        /// リードをいちばんよく当たる向きで塩基の単位に並べる
        /// </summary>
        /// <param name="p_対象">対象の配列</param>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_目印群">リードの目印</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>当たったリードの、向きを揃えた列と並びと向き</returns>
        private static List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> Get_並び群(byte[] p_対象, IReadOnlyList<byte[]> p_リード群, IReadOnlyList<ulong[]> p_目印群, ParallelOptions p_並列)
        {
            var l_索引 = new MinimizerIndex(p_対象);
            var l_結果 = new (byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)?[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, p_並列, x =>
            {
                var l_当たり群 = l_索引.Get_当たり群(x, p_目印群[x], p_リード群[x].Length);
                if (l_当たり群.Count > 0)
                {
                    var l_当たり = l_当たり群[0];
                    var l_リード = l_当たり.A_Is逆 ? LongSequence.Get_逆相補(p_リード群[x]) : p_リード群[x];
                    l_結果[x] = (l_リード, ReadAligner.Get_整列(p_対象, l_リード, l_当たり), l_当たり.A_Is逆);
                }
            });
            return [.. l_結果.Where(static x => x is not null).Select(static x => x!.Value)];
        }

        /// <summary>
        /// 端の重なりで、相手が 1 つに決まる配列どうしを繋ぐ
        /// </summary>
        /// <param name="p_配列群">アンプリコンの配列と、リードの数</param>
        /// <param name="p_はみ出し">重なりの外にはみ出してよい長さ</param>
        /// <returns>繋いだ配列</returns>
        public static List<byte[]> Get_繋いだ配列群(IReadOnlyList<(byte[] A_配列, int A_数)> p_配列群, int p_はみ出し)
        {
            // リードの多い配列を組み合わせると大半を説明できる配列 (同じアンプリコンの欠けた写し、隣まで読み通した産物、
            // アンプリコンどうしが繋がった人工の分子) は除く
            List<byte[]> l_残り = [];
            List<int> l_残りの数 = [];
            List<MinimizerIndex> l_索引群 = [];
            foreach (var (l_配列, l_リード数) in p_配列群.OrderByDescending(static x => x.A_数).ThenByDescending(static x => x.A_配列.Length))
            {
                if (Get_覆う割合(l_索引群, l_配列) < C_説明できる割合)
                {
                    l_残り.Add(l_配列);
                    l_残りの数.Add(l_リード数);
                    l_索引群.Add(new MinimizerIndex(l_配列));
                }
            }

            // 端は 番号 * 2 (始まり) と 番号 * 2 + 1 (終わり)
            var l_向き群 = l_残り.Select(static x => new[] { x, LongSequence.Get_逆相補(x) }).ToList();
            var l_候補群 = Enumerable.Range(0, l_残り.Count * 2).Select(static _ => new List<(int A_相手, int A_残す, int A_捨てる)>()).ToList();
            var l_頭の鍵 = l_向き群.Select(static x => x.Select(static y => Get_kmer群(y.AsSpan(0, Math.Min(y.Length, C_重なりを探す長さ)))).ToArray()).ToList();
            var l_尾の鍵 = l_向き群.Select(static x => x.Select(static y => Get_kmer群(y.AsSpan(Math.Max(0, y.Length - C_重なりを探す長さ)))).ToArray()).ToList();
            for (var l_i = 0; l_i < l_残り.Count; l_i++)
            {
                for (var l_j = l_i + 1; l_j < l_残り.Count; l_j++)
                {
                    for (var l_組 = 0; l_組 < 4; l_組++)
                    {
                        var (l_a向き, l_b向き) = (l_組 >> 1, l_組 & 1);
                        if (!l_尾の鍵[l_i][l_a向き].Overlaps(l_頭の鍵[l_j][l_b向き])
                            || Get_重なり(l_向き群[l_i][l_a向き], l_向き群[l_j][l_b向き], p_はみ出し) is not { } l_重なり)
                        {
                            continue;
                        }

                        var l_a端 = (l_i * 2) + (l_a向き == 0 ? 1 : 0);
                        var l_b端 = (l_j * 2) + (l_b向き == 0 ? 0 : 1);
                        var (l_残す, l_捨てる) = l_重なり;
                        l_候補群[l_a端].Add((l_b端, l_残す, l_捨てる));
                        // 逆から辿るときは、b の逆相補の後に a の逆相補が続く
                        l_候補群[l_b端].Add((l_a端, l_残り[l_j].Length - l_捨てる, l_残り[l_i].Length - l_残す));
                    }
                }
            }

            // 相手が 2 つ以上でも、リードの数が桁違いに多い相手があればそれを取る (短い副産物に邪魔されないように)
            foreach (var l_候補 in l_候補群.Where(static x => x.Count > 1))
            {
                var l_多い順 = l_候補.OrderByDescending(x => l_残りの数[x.A_相手 / 2]).ToList();
                if (l_残りの数[l_多い順[0].A_相手 / 2] >= C_桁違いの比 * l_残りの数[l_多い順[1].A_相手 / 2])
                {
                    l_候補.RemoveRange(0, l_候補.Count);
                    l_候補.Add(l_多い順[0]);
                }
            }

            var l_相手 = Enumerable.Range(0, l_候補群.Count)
                .Select(x => l_候補群[x] is [var l_唯一] && l_候補群[l_唯一.A_相手] is [var l_返し] && l_返し.A_相手 == x ? l_唯一.A_相手 : -1)
                .ToArray();
            var l_分かれる端 = l_候補群.Count(static x => x.Count > 1);
            var l_使用済み = new bool[l_残り.Count];
            List<byte[]> l_結果 = [];

            // 相手のない端から辿る (輪になるものは、後でどこか 1 か所から辿って切る)
            foreach (var l_始め in Enumerable.Range(0, l_相手.Length).OrderBy(x => l_相手[x] < 0 ? 0 : 1).ThenBy(static x => x))
            {
                var l_番号 = l_始め / 2;
                if (l_使用済み[l_番号])
                {
                    continue;
                }

                var l_入口 = l_始め;
                var l_今 = l_向き群[l_番号][l_入口 & 1];
                List<byte> l_配列 = [.. l_今];
                l_使用済み[l_番号] = true;
                while (true)
                {
                    var l_出口 = l_入口 ^ 1;
                    var l_次の端 = l_相手[l_出口];
                    if (l_次の端 < 0 || l_使用済み[l_次の端 / 2])
                    {
                        break;
                    }

                    var (_, l_残す, l_捨てる) = l_候補群[l_出口][0];
                    var l_次 = l_向き群[l_次の端 / 2][l_次の端 & 1];
                    var l_切る位置 = Math.Clamp(l_配列.Count - l_今.Length + l_残す, 0, l_配列.Count);
                    l_配列.RemoveRange(l_切る位置, l_配列.Count - l_切る位置);
                    l_配列.AddRange(l_次.AsSpan(l_捨てる));
                    l_使用済み[l_次の端 / 2] = true;
                    (l_今, l_入口) = (l_次, l_次の端);
                }

                l_結果.Add([.. l_配列]);
            }

            // 繋がらずに残った短い配列のうち、半分以上が長い配列にあるものは副産物とみて捨てる
            List<byte[]> l_残す配列群 = [];
            List<MinimizerIndex> l_残す索引群 = [];
            var l_長さの中央値 = Get_中央値(l_残り.Select(static x => x.Length));
            foreach (var l_配列 in l_結果.OrderByDescending(static x => x.Length))
            {
                if (l_配列.Length >= l_長さの中央値 || Get_覆う割合(l_残す索引群, l_配列) < C_副産物とみなす割合)
                {
                    l_残す配列群.Add(l_配列);
                    l_残す索引群.Add(new MinimizerIndex(l_配列));
                }
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] ほかで説明できる {p_配列群.Count - l_残り.Count:N0} 本を除き、残り {l_残り.Count:N0} 本を端の重なりで {l_結果.Count:N0} 本に繋いだ (相手が 2 つ以上あって繋がない端 {l_分かれる端:N0})、短い副産物 {l_結果.Count - l_残す配列群.Count:N0} 本を捨てた"));
            return l_残す配列群;
        }

        /// <summary>
        /// a の末尾が b の先頭に重なれば、a から残す長さと b の捨てる長さを返す
        /// </summary>
        /// <param name="p_a">前の配列</param>
        /// <param name="p_b">後ろの配列</param>
        /// <param name="p_はみ出し">重なりの外にはみ出してよい長さ</param>
        /// <returns>重なりの中ほどで継ぐ位置、重ならなければ null</returns>
        internal static (int A_残す, int A_捨てる)? Get_重なり(byte[] p_a, byte[] p_b, int p_はみ出し)
        {
            var l_ずれ = Math.Max(0, p_a.Length - C_重なりを探す長さ);
            var l_a = p_a.AsSpan(l_ずれ);
            var l_b = p_b.AsSpan(0, Math.Min(p_b.Length, C_重なりを探す長さ));
            var l_幅 = l_b.Length + 1;
            var l_表 = new int[(l_a.Length + 1) * l_幅];
            var (l_最良, l_最良i, l_最良j) = (0, 0, 0);
            for (var l_i = 1; l_i <= l_a.Length; l_i++)
            {
                for (var l_j = 1; l_j <= l_b.Length; l_j++)
                {
                    var l_番 = (l_i * l_幅) + l_j;
                    var l_値 = Math.Max(0, Math.Max(l_表[l_番 - l_幅 - 1] + (l_a[l_i - 1] == l_b[l_j - 1] ? 1 : -3), Math.Max(l_表[l_番 - l_幅], l_表[l_番 - 1]) - 3));
                    l_表[l_番] = l_値;
                    if (l_値 > l_最良 && l_a.Length - l_i <= p_はみ出し)
                    {
                        (l_最良, l_最良i, l_最良j) = (l_値, l_i, l_j);
                    }
                }
            }

            if (l_最良 < C_重なりの下限 / 2)
            {
                return null;
            }

            // 辿り戻して、並びの長さと一致の数と、中ほどの対応する位置を求める
            List<(int A_i, int A_j)> l_一致群 = [];
            var l_列の数 = 0;
            var (l_x, l_y) = (l_最良i, l_最良j);
            while (l_x > 0 && l_y > 0 && l_表[(l_x * l_幅) + l_y] > 0)
            {
                var l_番 = (l_x * l_幅) + l_y;
                var l_Is一致 = l_a[l_x - 1] == l_b[l_y - 1];
                l_列の数++;
                if (l_表[l_番] == l_表[l_番 - l_幅 - 1] + (l_Is一致 ? 1 : -3))
                {
                    l_x--;
                    l_y--;
                    if (l_Is一致)
                    {
                        l_一致群.Add((l_x, l_y));
                    }
                }
                else if (l_表[l_番] == l_表[l_番 - l_幅] - 3)
                {
                    l_x--;
                }
                else
                {
                    l_y--;
                }
            }

            var l_割合 = l_一致群.Count / (double)Math.Max(1, l_列の数);
            var l_はみ出し = l_a.Length - l_最良i + l_y;
            if (l_列の数 < C_重なりの下限 || l_y > p_はみ出し || l_割合 < C_重なりの一致の割合
                || (l_列の数 < C_違いを許す重なり && l_割合 < 1D) || l_はみ出し > Math.Max(C_重なりの下限, l_列の数))
            {
                return null;
            }

            var l_中 = l_一致群[l_一致群.Count / 2];
            return (l_ずれ + l_中.A_i, l_中.A_j);
        }

        /// <summary>
        /// 挿入を読んだリードで磨き、深さの足りない所で切って、向きを揃える
        /// </summary>
        /// <param name="p_配列群">繋いだ配列</param>
        /// <param name="p_リード群">切ったリード</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>配列</returns>
        private static List<形を決めた配列> Get_磨いた配列群(List<byte[]> p_配列群, List<切ったリード> p_リード群, ParallelOptions p_並列)
        {
            // リードごとに、いちばんよく当たる配列を選ぶ
            var l_索引群 = p_配列群.Select(static x => new MinimizerIndex(x)).ToList();
            var l_当たり先 = new (int A_配列, ReadMapping A_当たり)?[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, p_並列, x =>
            {
                var l_リード = p_リード群[x].A_内;
                var l_目印 = Minimizer.Get_目印群(l_リード);
                for (var l_番 = 0; l_番 < l_索引群.Count; l_番++)
                {
                    var l_当たり群 = l_索引群[l_番].Get_当たり群(x, l_目印, l_リード.Length);
                    if (l_当たり群.Count > 0 && (l_当たり先[x] is not { } l_前 || l_当たり群[0].A_得点 > l_前.A_当たり.A_得点))
                    {
                        l_当たり先[x] = (l_番, l_当たり群[0]);
                    }
                }
            });

            // 深いアンプリコンが浅いアンプリコンの分まで使わないよう、位置ごとの深さで上限を掛ける
            var l_深さ群 = p_配列群.Select(static x => new int[x.Length]).ToList();
            var l_使う = p_配列群.Select(static _ => new List<int>()).ToList();
            foreach (var l_番 in Enumerable.Range(0, p_リード群.Count).Where(x => l_当たり先[x] is not null).OrderBy(static x => Get_擬似乱数(x)))
            {
                var (l_配列, l_当たり) = l_当たり先[l_番]!.Value;
                var l_区間 = l_深さ群[l_配列].AsSpan(l_当たり.A_対象開始, l_当たり.A_対象終了 - l_当たり.A_対象開始);
                if (l_区間[0] >= C_磨きの深さ && l_区間[^1] >= C_磨きの深さ && l_区間[l_区間.Length / 2] >= C_磨きの深さ)
                {
                    continue;
                }

                foreach (ref var l_深さ in l_区間)
                {
                    l_深さ++;
                }

                l_使う[l_配列].Add(l_番);
            }

            List<形を決めた配列> l_結果 = [];
            var l_切った数 = 0;
            for (var l_番 = 0; l_番 < p_配列群.Count; l_番++)
            {
                if (l_使う[l_番].Count == 0)
                {
                    continue;
                }

                var l_リード群 = l_使う[l_番].Select(x => p_リード群[x].A_内).ToList();
                var l_配列 = Get_磨いた配列(p_配列群[l_番], l_リード群, p_並列);
                var l_目印群 = l_リード群.Select(static x => Minimizer.Get_目印群(x)).ToList();
                var l_並び群 = Get_並び群(l_配列, l_リード群, l_目印群, p_並列);
                (l_配列, _) = ConsensusPolisher.Get_鎖で割れた塩基を直した配列(l_配列, l_並び群);
                var l_欠け = ConsensusPolisher.Get_欠けた塩基(l_配列, l_並び群, 0, l_配列.Length);
                if (l_欠け.Count > 0)
                {
                    List<byte> l_足した = [.. l_配列];
                    foreach (var (l_位置, l_塩基) in l_欠け.Select(static x => (x.A_位置, x.A_塩基)).OrderByDescending(static x => x.A_位置))
                    {
                        l_足した.InsertRange(l_位置 + 1, l_塩基);
                    }

                    l_配列 = [.. l_足した];
                    l_並び群 = Get_並び群(l_配列, l_リード群, l_目印群, p_並列);
                }

                // 読んだ向きの票 (正ならリードの順向きが配列の順向き)
                var l_票 = l_使う[l_番].Sum(x => p_リード群[x].A_向き * (l_当たり先[x]!.Value.A_当たり.A_Is逆 ? -1 : 1));
                var l_深さ差 = new int[l_配列.Length + 1];
                foreach (var (_, l_並び, _) in l_並び群)
                {
                    l_深さ差[l_並び.A_対象開始]++;
                    l_深さ差[l_並び.A_対象終了]--;
                }

                List<byte[]> l_断片群 = [];
                var l_深さ = 0;
                var l_始まり = -1;
                for (var l_位置 = 0; l_位置 <= l_配列.Length; l_位置++)
                {
                    l_深さ += l_深さ差[l_位置];
                    if (l_位置 < l_配列.Length && l_深さ >= C_挿入の深さの下限)
                    {
                        l_始まり = l_始まり < 0 ? l_位置 : l_始まり;
                        continue;
                    }

                    if (l_始まり >= 0 && l_位置 - l_始まり >= C_配列の長さの下限)
                    {
                        l_断片群.Add(l_配列[l_始まり..l_位置]);
                    }

                    l_始まり = -1;
                }

                l_切った数 += Math.Max(0, l_断片群.Count - 1);
                l_結果.AddRange(l_断片群.Select(x => new 形を決めた配列(LongSequence.Get_文字列(l_票 < 0 ? LongSequence.Get_逆相補(x) : x), 配列の形.断片)));
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 挿入を読んだリードが {C_挿入の深さの下限} 本に満たない所で切った数 {l_切った数:N0}"));
            return [.. l_結果.OrderByDescending(static x => x.A_配列.Length).ThenBy(static x => x.A_配列, StringComparer.Ordinal)];
        }

        /// <summary>
        /// 両方の端の k-mer の集まり (重なりの候補を絞る)
        /// </summary>
        /// <param name="p_列">符号の列</param>
        /// <returns>k-mer</returns>
        private static HashSet<int> Get_kmer群(ReadOnlySpan<byte> p_列)
        {
            HashSet<int> l_結果 = [];
            var l_値 = 0;
            for (var l_位置 = 0; l_位置 < p_列.Length; l_位置++)
            {
                l_値 = ((l_値 << 2) | p_列[l_位置]) & ((1 << (2 * C_重なりのk長)) - 1);
                if (l_位置 >= C_重なりのk長 - 1)
                {
                    _ = l_結果.Add(l_値);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 中央値 (空なら 0)
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値</returns>
        private static int Get_中央値(IEnumerable<int> p_値群)
        {
            var l_順 = p_値群.Order().ToList();
            return l_順.Count == 0 ? 0 : l_順[l_順.Count / 2];
        }

        /// <summary>
        /// 番号から決まる擬似乱数 (SplitMix64 の仕上げ)
        /// </summary>
        /// <param name="p_番号">番号</param>
        /// <returns>擬似乱数</returns>
        private static ulong Get_擬似乱数(int p_番号)
        {
            var l_値 = unchecked(((ulong)p_番号 + 1UL) * 0x9E3779B97F4A7C15UL);
            l_値 = unchecked((l_値 ^ (l_値 >> 30)) * 0xBF58476D1CE4E5B9UL);
            l_値 = unchecked((l_値 ^ (l_値 >> 27)) * 0x94D049BB133111EBUL);
            return l_値 ^ (l_値 >> 31);
        }

        #endregion

        #region 内部の型

        /// <summary>
        /// 切ったリード
        /// </summary>
        /// <param name="A_外">プライマーを含むアンプリコンの範囲</param>
        /// <param name="A_内">プライマーの内側 (挿入)</param>
        /// <param name="A_Is両端">両端のプライマーが見つかったか</param>
        /// <param name="A_向き">ゲノムの順鎖なら 1、逆なら -1、分からなければ 0</param>
        private sealed record 切ったリード(byte[] A_外, byte[] A_内, bool A_Is両端, int A_向き);

        #endregion
    }
}
