using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 長いリードで組み立てた配列の塩基を、同じ試料の短いリードで直す
    /// </summary>
    /// <remarks>
    /// Nanopore の組み立てに残る読み誤り (修飾塩基の置換、同じ塩基の連続や短い反復の欠失) は、短いリードの読み誤りと重ならない。
    /// 短いリードを配列に並べ、揃っている列で配列を小区間に分け、区間を通して読んだリードの大半が同じ別の列を読んでいる区間だけを置き換える。
    /// 直すのは小区間の中の塩基だけで、配列の繋がり・本数・形は変えない。
    /// 2 つの株が混ざった試料で片方の株の塩基に寄せないよう、置き換える列がほかのどの列よりも 4 倍以上、今の配列の列の 19 倍以上多いときだけ直し、
    /// 長いリードで株の違いが見つかった位置を含む区間は、短いリードがどちらに偏っていても直さない
    /// (短いリードの株の割合が長いリードと違うと、株の違いの一部だけがもう一方の株の塩基になり、どの株にもない配列になるため)。
    /// 少数側の配列と、混入を疑う配列は直さない (少数側は本体に当たるリードに塩基を書き換えられるため)。
    /// </remarks>
    internal static class ShortReadCorrector
    {
        #region 定数

        /// <summary>
        /// 直す配列ごとの、使う短いリードの平均の深さの上限
        /// </summary>
        private const double C_深さの上限 = 200D;

        /// <summary>
        /// まとめて当てるリードの数
        /// </summary>
        private const int C_束の大きさ = 20000;

        /// <summary>
        /// 直しを繰り返す回数の上限 (誤りの固まった所は、直すたびに並ぶリードが増える)
        /// </summary>
        private const int C_回数の上限 = 3;

        /// <summary>
        /// 環の継ぎ目を跨ぐために両端に足す長さ
        /// </summary>
        private const int C_環の足し = 1000;

        /// <summary>
        /// 最もよく当たる所に対して、同じく当たるとみなす得点の割合
        /// </summary>
        private const double C_同じく当たる得点の割合 = 0.95D;

        /// <summary>
        /// 使う当たりに要る、並んだ部分のリードの長さに対する割合
        /// </summary>
        private const double C_並んだ割合の下限 = 0.5D;

        /// <summary>
        /// 使う当たりの、並んだ列に対する違いの割合の上限
        /// </summary>
        private const double C_違いの割合の上限 = 0.1D;

        /// <summary>
        /// 列が揃っているとみなす、一致するリードの割合
        /// </summary>
        private const double C_揃った割合 = 0.8D;

        /// <summary>
        /// 区切りのない区間を切り始める長さ
        /// </summary>
        private const int C_区間の目安 = 40;

        /// <summary>
        /// 区切りのない区間の長さの上限
        /// </summary>
        private const int C_区間の上限 = 100;

        /// <summary>
        /// 区切りを置かない反復の単位の長さの上限
        /// </summary>
        private const int C_反復の単位の上限 = 6;

        /// <summary>
        /// 反復とみなす、単位の後に単位ずれで一致が続く塩基数の下限 (単位がこれより長ければ単位の長さ)
        /// </summary>
        private const int C_反復の続きの下限 = 3;

        /// <summary>
        /// 区間を通して読んだとみなすのに要る、区間の外の塩基の数 (リードの端の近くは挿入・欠失が置換に並ぶため)
        /// </summary>
        private const int C_区間の脇 = 5;

        /// <summary>
        /// 置き換えるのに要る、区間を通して読んだリードの数
        /// </summary>
        private const int C_リードの下限 = 10;

        /// <summary>
        /// 置き換える列に要る、区間を通して読んだリードの中の割合
        /// </summary>
        private const double C_置き換える割合の下限 = 0.7D;

        /// <summary>
        /// 置き換える列が、ほかのどの列より多くなければならない倍率
        /// </summary>
        private const int C_ほかの列に対する倍率 = 4;

        /// <summary>
        /// 置き換える列が、今の配列の列より多くなければならない倍率 (今の配列の塩基も読まれている所は、読み誤りでなく株の違いのことがある)
        /// </summary>
        private const int C_今の列に対する倍率 = 19;

        /// <summary>
        /// 直さなかった区間のうち、割れているとログに数える、別の列の割合の下限
        /// </summary>
        private const double C_割れた割合の下限 = 0.3D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 短いリードで塩基を直した配列群を返す (並びと本数は変えない)
        /// </summary>
        /// <param name="p_配列群">長いリードで組み立てた配列群</param>
        /// <param name="p_短いリード">短いリードの塩基列 (ペアは対にせず 1 本ずつ)</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>直した配列群</returns>
        public static List<形を決めた配列> Get_直した配列群(List<形を決めた配列> p_配列群, IEnumerable<string> p_短いリード, int p_スレッド数)
        {
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            var l_対象番号群 = Enumerable.Range(0, p_配列群.Count).Where(x => p_配列群[x].A_少数側 is null).ToArray();
            if (l_対象番号群.Length == 0)
            {
                return p_配列群;
            }

            var l_直す = l_対象番号群.Select(x => p_配列群[x].A_混入 is not { A_Is混入の疑い: true }).ToArray();
            var l_配列 = l_対象番号群.Select(x => LongSequence.Get_符号列(p_配列群[x].A_配列)).ToArray();
            var l_Is環 = l_対象番号群.Select(x => p_配列群[x].A_形 == 配列の形.環状).ToArray();
            var l_リード群 = Get_使うリード(l_配列, l_Is環, l_直す, p_短いリード, l_並列);
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 短いリード: 直す配列に当たった {l_リード群.Count:N0} 本を使う"));

            var l_編集群 = l_対象番号群.Select(static _ => new List<(int A_位置, int A_元の長さ, int A_新しい長さ)>()).ToArray();
            var l_残す位置 = l_対象番号群.Select(x => p_配列群[x].A_株の違う位置群.Order().ToArray()).ToArray();
            for (var l_回 = 0; l_回 < C_回数の上限; l_回++)
            {
                var l_当て先 = Get_当て先(l_配列, l_Is環);
                var l_並び群 = Get_並び群(l_当て先, l_リード群, l_並列);
                var l_直した区間 = 0;
                var l_直した距離 = 0;
                var l_割れた区間 = 0;
                var l_浅い塩基 = 0;
                var l_株の区間 = 0;
                for (var l_番 = 0; l_番 < l_対象番号群.Length; l_番++)
                {
                    if (!l_直す[l_番])
                    {
                        continue;
                    }

                    var (l_置換群, l_割れ, l_浅い) = Get_置き換え(l_当て先[l_番], l_並び群[l_番], l_Is環[l_番] ? Get_環の足し長(l_配列[l_番].Length) : 0, l_配列[l_番].Length);
                    l_割れた区間 += l_割れ;
                    l_株の区間 += l_置換群.RemoveAll(x => Is株の違いを含む(l_残す位置[l_番], x.A_位置, x.A_長さ, l_Is環[l_番] ? l_配列[l_番].Length : 0));
                    l_浅い塩基 += l_浅い;
                    l_直した区間 += l_置換群.Count;
                    l_直した距離 += l_置換群.Sum(x => ReadAligner.Get_編集距離(LongSequence.Get_文字列(l_配列[l_番].AsSpan(x.A_位置, x.A_長さ)), LongSequence.Get_文字列(x.A_塩基)));
                    var l_回の始まり = l_編集群[l_番].Count;
                    foreach (var (l_位置, l_長さ, l_塩基) in Enumerable.Reverse(l_置換群))
                    {
                        l_編集群[l_番].Add((l_位置, l_長さ, l_塩基.Length));
                        l_配列[l_番] = [.. l_配列[l_番].AsSpan(0, l_位置), .. l_塩基, .. l_配列[l_番].AsSpan(l_位置 + l_長さ)];
                    }

                    var l_回の編集 = l_編集群[l_番].GetRange(l_回の始まり, l_編集群[l_番].Count - l_回の始まり);
                    l_残す位置[l_番] = [.. l_残す位置[l_番].Select(x => Get_直した後の位置(x + 1, l_回の編集) - 1)];
                }

                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 短いリードで直す {l_回 + 1} 回目: {l_直した区間:N0} 区間 (違う塩基 {l_直した距離:N0} 個) を直した。割れていて直さなかった区間 {l_割れた区間:N0}、株の違う所で直さなかった区間 {l_株の区間:N0}、深さ {C_リードの下限} 未満で確かめられない塩基 {l_浅い塩基:N0}"));
                if (l_直した区間 == 0)
                {
                    break;
                }
            }

            var l_結果 = new List<形を決めた配列>(p_配列群);
            for (var l_番 = 0; l_番 < l_対象番号群.Length; l_番++)
            {
                if (l_編集群[l_番].Count == 0)
                {
                    continue;
                }

                var l_元 = l_結果[l_対象番号群[l_番]];
                var l_文字列 = LongSequence.Get_文字列(l_配列[l_番]);
                l_結果[l_対象番号群[l_番]] = l_元.A_形 == 配列の形.末端反復 && LongReadAssembler.Get_両端の反復長(l_文字列) is > 0 and var l_反復長
                    ? l_元 with { A_配列 = l_文字列, A_末端反復長 = l_反復長 }
                    : l_元 with { A_配列 = l_文字列 };
            }

            // 少数側の配列の variant_at は、親の直しで長さが変わった分だけずらす
            for (var l_番号 = 0; l_番号 < l_結果.Count; l_番号++)
            {
                if (l_結果[l_番号].A_少数側 is not { A_親番号: { } l_親, A_位置: { } l_位置 } l_印)
                {
                    continue;
                }

                var l_番 = Array.IndexOf(l_対象番号群, l_親 - 1);
                if (l_番 >= 0)
                {
                    l_結果[l_番号] = l_結果[l_番号] with { A_少数側 = l_印 with { A_位置 = Get_直した後の位置(l_位置, l_編集群[l_番]) } };
                }
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 直しを順に適用した後の、1 から始まる位置
        /// </summary>
        /// <param name="p_位置">直す前の位置</param>
        /// <param name="p_編集群">適用した順の直し (回ごとに後ろから)</param>
        /// <returns>直した後の位置</returns>
        private static int Get_直した後の位置(int p_位置, List<(int A_位置, int A_元の長さ, int A_新しい長さ)> p_編集群)
        {
            foreach (var (l_始まり, l_元の長さ, l_新しい長さ) in p_編集群)
            {
                if (l_始まり + l_元の長さ <= p_位置 - 1)
                {
                    p_位置 += l_新しい長さ - l_元の長さ;
                }
            }

            return p_位置;
        }

        /// <summary>
        /// 区間かそのすぐ脇に、株の違いが見つかった位置があるか
        /// </summary>
        /// <param name="p_位置群">株の違いが見つかった位置 (昇順)</param>
        /// <param name="p_位置">区間の始まり</param>
        /// <param name="p_長さ">区間の長さ</param>
        /// <param name="p_周長">環なら配列の長さ (継ぎ目の向こうも脇とみる)、環でなければ 0</param>
        /// <returns>含むなら真</returns>
        private static bool Is株の違いを含む(int[] p_位置群, int p_位置, int p_長さ, int p_周長)
        {
            var l_から = p_位置 - C_区間の脇;
            var l_まで = p_位置 + p_長さ + C_区間の脇;
            return p_位置群.Any(x => (x >= l_から && x < l_まで) || (p_周長 > 0 && ((x - p_周長 >= l_から && x - p_周長 < l_まで) || (x + p_周長 >= l_から && x + p_周長 < l_まで))));
        }

        /// <summary>
        /// 環の両端に足す長さ
        /// </summary>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns>足す長さ</returns>
        private static int Get_環の足し長(int p_長さ)
        {
            return Math.Min(p_長さ, C_環の足し);
        }

        /// <summary>
        /// リードを当てる配列 (環は両端に反対の端を足して、継ぎ目も内側にする)
        /// </summary>
        /// <param name="p_配列">配列群</param>
        /// <param name="p_Is環">環か</param>
        /// <returns>当てる配列</returns>
        private static byte[][] Get_当て先(byte[][] p_配列, bool[] p_Is環)
        {
            return [.. p_配列.Select((x, i) =>
            {
                if (!p_Is環[i])
                {
                    return x;
                }

                var l_足し = Get_環の足し長(x.Length);
                return [.. x.AsSpan(x.Length - l_足し), .. x, .. x.AsSpan(0, l_足し)];
            })];
        }

        /// <summary>
        /// 最もよく当たる所 (同じく当たる所が複数あればすべて) を返す
        /// </summary>
        /// <param name="p_索引群">当て先の索引</param>
        /// <param name="p_リード">符号の列</param>
        /// <returns>当て先の番号と当たり</returns>
        private static List<(int A_対象, ReadMapping A_当たり)> Get_当たり(MinimizerIndex[] p_索引群, byte[] p_リード)
        {
            var l_目印 = Minimizer.Get_目印群(p_リード);
            List<(int A_対象, ReadMapping A_当たり)> l_候補 = [];
            for (var l_番 = 0; l_番 < p_索引群.Length; l_番++)
            {
                foreach (var l_当たり in p_索引群[l_番].Get_当たり群(0, l_目印, p_リード.Length))
                {
                    l_候補.Add((l_番, l_当たり));
                }
            }

            if (l_候補.Count > 1)
            {
                var l_最高 = l_候補.Max(static x => x.A_当たり.A_得点);
                _ = l_候補.RemoveAll(x => x.A_当たり.A_得点 < C_同じく当たる得点の割合 * l_最高);
            }

            return l_候補;
        }

        /// <summary>
        /// 直す配列に当たるリードを、配列ごとの深さが上限に届くまで集める
        /// </summary>
        /// <param name="p_配列">配列群</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_直す">直す配列か (直さない配列は、リードの取り合いにだけ使う)</param>
        /// <param name="p_短いリード">短いリードの塩基列</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>使うリード</returns>
        private static List<byte[]> Get_使うリード(byte[][] p_配列, bool[] p_Is環, bool[] p_直す, IEnumerable<string> p_短いリード, ParallelOptions p_並列)
        {
            var l_索引群 = Get_当て先(p_配列, p_Is環).Select(static x => new MinimizerIndex(x)).ToArray();
            var l_塩基の合計 = new double[p_配列.Length];
            List<byte[]> l_結果 = [];
            foreach (var l_束 in p_短いリード.Chunk(C_束の大きさ))
            {
                var l_符号群 = new byte[l_束.Length][];
                var l_当たり群 = new List<(int A_対象, ReadMapping A_当たり)>[l_束.Length];
                _ = Parallel.For(0, l_束.Length, p_並列, x =>
                {
                    l_符号群[x] = LongSequence.Get_符号列(l_束[x]);
                    l_当たり群[x] = Get_当たり(l_索引群, l_符号群[x]);
                });

                for (var l_番 = 0; l_番 < l_束.Length; l_番++)
                {
                    var l_Is使う = false;
                    foreach (var (l_対象, l_当たり) in l_当たり群[l_番])
                    {
                        if (!p_直す[l_対象] || l_塩基の合計[l_対象] >= C_深さの上限 * p_配列[l_対象].Length)
                        {
                            continue;
                        }

                        l_塩基の合計[l_対象] += l_当たり.A_対象終了 - l_当たり.A_対象開始;
                        l_Is使う = true;
                    }

                    if (l_Is使う)
                    {
                        l_結果.Add(l_符号群[l_番]);
                    }
                }

                if (Enumerable.Range(0, p_配列.Length).All(x => !p_直す[x] || l_塩基の合計[x] >= C_深さの上限 * p_配列[x].Length))
                {
                    break;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// リードを当て先に並べ直し、よく合う並びを当て先ごとに分ける
        /// </summary>
        /// <param name="p_当て先">当て先</param>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_並列">並列の指定</param>
        /// <returns>当て先ごとの、向きを揃えたリードと並び</returns>
        private static List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)>[] Get_並び群(byte[][] p_当て先, List<byte[]> p_リード群, ParallelOptions p_並列)
        {
            var l_索引群 = p_当て先.Select(static x => new MinimizerIndex(x)).ToArray();
            var l_並び = new List<(int A_対象, byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)>[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, p_並列, x =>
            {
                List<(int A_対象, byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_良い = [];
                byte[]? l_逆 = null;
                foreach (var (l_対象, l_当たり) in Get_当たり(l_索引群, p_リード群[x]))
                {
                    var l_リード = l_当たり.A_Is逆 ? l_逆 ??= LongSequence.Get_逆相補(p_リード群[x]) : p_リード群[x];
                    var l_整列 = ReadAligner.Get_整列(p_当て先[l_対象], l_リード, l_当たり);
                    if (Is良い並び(p_当て先[l_対象], l_リード, l_整列))
                    {
                        l_良い.Add((l_対象, l_リード, l_整列, l_当たり.A_Is逆));
                    }
                }

                l_並び[x] = l_良い;
            });

            var l_結果 = p_当て先.Select(static _ => new List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)>()).ToArray();
            foreach (var l_一覧 in l_並び)
            {
                foreach (var (l_対象, l_リード, l_整列, l_Is逆) in l_一覧)
                {
                    l_結果[l_対象].Add((l_リード, l_整列, l_Is逆));
                }
            }

            return l_結果;
        }

        /// <summary>
        /// リードの半分以上が並び、違いの少ない並びか
        /// </summary>
        /// <param name="p_対象">当て先</param>
        /// <param name="p_リード">向きを揃えたリード</param>
        /// <param name="p_並び">並び</param>
        /// <returns>使えるなら真</returns>
        private static bool Is良い並び(byte[] p_対象, byte[] p_リード, BaseAlignment p_並び)
        {
            var l_位置群 = p_並び.A_位置群;
            var l_列数 = l_位置群.Length - 1;
            if (l_列数 <= 0 || l_位置群[^1] - l_位置群[0] < C_並んだ割合の下限 * p_リード.Length)
            {
                return false;
            }

            var l_違い = 0;
            for (var l_列 = 0; l_列 < l_列数; l_列++)
            {
                var l_長さ = l_位置群[l_列 + 1] - l_位置群[l_列];
                l_違い += l_長さ == 0 ? 1 : l_長さ - 1 + (p_リード[l_位置群[l_列]] == p_対象[p_並び.A_対象開始 + l_列] ? 0 : 1);
            }

            return l_違い <= C_違いの割合の上限 * l_列数;
        }

        /// <summary>
        /// 小区間ごとのリードの列を数え、置き換える区間を返す
        /// </summary>
        /// <param name="p_当て先">当て先 (環は両端に足してある)</param>
        /// <param name="p_並び群">当て先に並べたリード</param>
        /// <param name="p_足し">当て先の先頭に足した長さ</param>
        /// <param name="p_長さ">元の配列の長さ</param>
        /// <returns>元の配列の上の置き換え (位置の順)、割れていて直さなかった区間の数、確かめられない塩基の数</returns>
        private static (List<(int A_位置, int A_長さ, byte[] A_塩基)> A_置換群, int A_割れ, int A_浅い) Get_置き換え(byte[] p_当て先, List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> p_並び群, int p_足し, int p_長さ)
        {
            var l_長さ = p_当て先.Length;
            var l_深さ = new int[l_長さ];
            var l_一致 = new int[l_長さ];
            foreach (var (l_リード, l_並び, _) in p_並び群)
            {
                for (var l_列 = 0; l_列 + 1 < l_並び.A_位置群.Length; l_列++)
                {
                    var l_位置 = l_並び.A_対象開始 + l_列;
                    var l_始まり = l_並び.A_位置群[l_列];
                    l_深さ[l_位置]++;
                    if (l_並び.A_位置群[l_列 + 1] - l_始まり == 1 && l_リード[l_始まり] == p_当て先[l_位置])
                    {
                        l_一致[l_位置]++;
                    }
                }
            }

            var l_揃い = new bool[l_長さ];
            var l_浅い = 0;
            for (var l_位置 = 0; l_位置 < l_長さ; l_位置++)
            {
                l_揃い[l_位置] = l_深さ[l_位置] < C_リードの下限 || l_一致[l_位置] >= C_揃った割合 * l_深さ[l_位置];
                l_浅い += l_深さ[l_位置] < C_リードの下限 && l_位置 >= p_足し && l_位置 < p_足し + p_長さ ? 1 : 0;
            }

            var l_区切り = Get_区切り(p_当て先, l_揃い, p_足し, p_足し + p_長さ);
            var l_順 = p_並び群.OrderBy(static x => x.A_並び.A_対象開始).ToList();
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_有効 = [];
            var l_次 = 0;
            List<(int A_位置, int A_長さ, byte[] A_塩基)> l_置換群 = [];
            var l_割れ = 0;
            Dictionary<string, (int A_数, int A_逆の数)> l_数 = new(StringComparer.Ordinal);
            for (var l_区間 = 0; l_区間 + 1 < l_区切り.Count; l_区間++)
            {
                var l_a = l_区切り[l_区間];
                var l_b = l_区切り[l_区間 + 1];
                var l_左 = Math.Max(0, l_a - C_区間の脇);
                var l_右 = Math.Min(l_長さ, l_b + C_区間の脇);
                while (l_次 < l_順.Count && l_順[l_次].A_並び.A_対象開始 <= l_左)
                {
                    l_有効.Add(l_順[l_次++]);
                }

                _ = l_有効.RemoveAll(x => x.A_並び.A_対象終了 <= l_左);
                if (l_a < p_足し || l_b > p_足し + p_長さ || l_揃い.AsSpan(l_a, l_b - l_a).IndexOf(false) < 0)
                {
                    continue;
                }

                l_数.Clear();
                var l_合計 = 0;
                var l_逆の合計 = 0;
                foreach (var (l_リード, l_並び, l_Is逆) in l_有効)
                {
                    if (l_並び.A_対象終了 < l_右)
                    {
                        continue;
                    }

                    var l_始まり = l_並び.A_位置群[l_a - l_並び.A_対象開始];
                    var l_終わり = l_並び.A_位置群[l_b - l_並び.A_対象開始];
                    var l_部分 = LongSequence.Get_文字列(l_リード.AsSpan(l_始まり, l_終わり - l_始まり));
                    var (l_前の数, l_前の逆) = l_数.GetValueOrDefault(l_部分);
                    l_数[l_部分] = (l_前の数 + 1, l_前の逆 + (l_Is逆 ? 1 : 0));
                    l_合計++;
                    l_逆の合計 += l_Is逆 ? 1 : 0;
                }

                if (l_合計 < C_リードの下限)
                {
                    continue;
                }

                var l_元 = LongSequence.Get_文字列(p_当て先.AsSpan(l_a, l_b - l_a));
                var l_別 = l_数.Where(x => !string.Equals(x.Key, l_元, StringComparison.Ordinal))
                    .OrderByDescending(static x => x.Value.A_数).ThenBy(static x => x.Key, StringComparer.Ordinal).FirstOrDefault();
                if (l_別.Key is null)
                {
                    continue;
                }

                var (l_別の数, l_別の逆) = l_別.Value;
                var l_今の数 = l_数.GetValueOrDefault(l_元).A_数;
                var l_次に多い = l_数.Where(x => !string.Equals(x.Key, l_別.Key, StringComparison.Ordinal)).Select(static x => x.Value.A_数).DefaultIfEmpty(0).Max();

                // 両方の向きのリードがあるのに片方の向きにしか出ない列は、短いリードの決まった所の読み誤りのことがある
                var l_Is片寄り = l_逆の合計 > 0 && l_逆の合計 < l_合計 && (l_別の逆 == 0 || l_別の逆 == l_別の数);
                if (!l_Is片寄り && l_別の数 >= C_置き換える割合の下限 * l_合計 && l_別の数 >= C_ほかの列に対する倍率 * l_次に多い && l_別の数 >= C_今の列に対する倍率 * l_今の数)
                {
                    l_置換群.Add((l_a - p_足し, l_b - l_a, LongSequence.Get_符号列(l_別.Key)));
                }
                else if (l_別の数 >= C_割れた割合の下限 * l_合計)
                {
                    l_割れ++;
                }
            }

            return (l_置換群, l_割れ, l_浅い);
        }

        /// <summary>
        /// 小区間の区切りの位置 (揃った列が 2 つ続き、その 2 塩基が違い、反復の中でない所)
        /// </summary>
        /// <remarks>
        /// 反復の中で切ると、足りない単位がリードによって区切りの左右に分かれて票が割れる。
        /// </remarks>
        /// <param name="p_配列">配列</param>
        /// <param name="p_揃い">列が揃っているか</param>
        /// <param name="p_固定1">必ず区切る位置</param>
        /// <param name="p_固定2">必ず区切る位置</param>
        /// <returns>0 と長さを含む区切り</returns>
        private static List<int> Get_区切り(byte[] p_配列, bool[] p_揃い, int p_固定1, int p_固定2)
        {
            var l_反復 = Get_反復の中(p_配列);
            List<int> l_区切り = [0];
            for (var l_位置 = 1; l_位置 < p_配列.Length; l_位置++)
            {
                var l_長さ = l_位置 - l_区切り[^1];
                var l_Is切れる = p_配列[l_位置 - 1] != p_配列[l_位置] && !l_反復[l_位置 - 1] && !l_反復[l_位置];
                if (l_位置 == p_固定1 || l_位置 == p_固定2
                    || (l_Is切れる && ((p_揃い[l_位置 - 1] && p_揃い[l_位置]) || l_長さ >= C_区間の目安))
                    || l_長さ >= C_区間の上限)
                {
                    l_区切り.Add(l_位置);
                }
            }

            l_区切り.Add(p_配列.Length);
            return l_区切り;
        }

        /// <summary>
        /// 単位が 6 塩基以下の反復 (同じ塩基の連続を含む) に入る位置に印を付ける
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>位置ごとの印</returns>
        private static bool[] Get_反復の中(byte[] p_配列)
        {
            var l_結果 = new bool[p_配列.Length];
            for (var l_単位 = 1; l_単位 <= C_反復の単位の上限; l_単位++)
            {
                var l_続き = 0;
                for (var l_位置 = l_単位; l_位置 <= p_配列.Length; l_位置++)
                {
                    if (l_位置 < p_配列.Length && p_配列[l_位置] == p_配列[l_位置 - l_単位])
                    {
                        l_続き++;
                        continue;
                    }

                    if (l_続き >= Math.Max(l_単位, C_反復の続きの下限))
                    {
                        Array.Fill(l_結果, true, l_位置 - l_続き - l_単位, l_続き + l_単位);
                    }

                    l_続き = 0;
                }
            }

            return l_結果;
        }

        #endregion
    }
}
