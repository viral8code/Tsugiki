using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 組み上げた配列で説明できない短いリードから、短い分節を組む
    /// </summary>
    /// <remarks>
    /// 長いリードだけで組むと、リードの長さの下限より短い分節 (A 型インフルエンザの分節 8 など) が出ない。
    /// 短いリードを初めから混ぜると、長いリードで組めている配列まで変わるので、先に組んだ配列に当たらない分だけを後から組む。
    /// 宿主の断片などを足さないように、先に組んだ配列に近い深さのものだけを返す。
    /// </remarks>
    internal static class ShortSegmentAssembler
    {
        #region 定数

        /// <summary>
        /// 足す配列の長さの下限
        /// </summary>
        private const int C_配列の長さの下限 = 500;

        /// <summary>
        /// 足すのに要る、いちばん深い配列に対する相対深さの下限
        /// </summary>
        private const double C_相対深さの下限 = 0.2D;

        /// <summary>
        /// 短い分節どうしがくっついたものかを調べる配列の長さの上限 (短い分節が数個ぶん)
        /// </summary>
        private const int C_調べる長さの上限 = 5000;

        /// <summary>
        /// 疑わしい配列を置き換えるのに要る、短いリードで組んだ配列が 1 本で覆う割合 (くっついた所に、読み誤りの長い繰り返しが挟まることがある)
        /// </summary>
        private const double C_置き換える割合 = 0.5D;

        /// <summary>
        /// 同じ配列が繰り返し並ぶ所として数える、当たりの長さの下限
        /// </summary>
        private const int C_繰り返しの長さの下限 = 300;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 短い分節を後ろに足す。先に組んだ配列が短い分節どうしのくっついたものなら、短いリードで組んだ配列に置き換える
        /// </summary>
        /// <remarks>
        /// 短い分節の丸ごとのリードは短い側にしかないので、長い側に入る少数のくっついたリードだけで配列ができることがある。
        /// </remarks>
        /// <param name="p_配列群">先に組み上げた配列</param>
        /// <param name="p_集まり">先の組み立てに使ったリード</param>
        /// <param name="p_長い割合">先の組み立てに使ったリードの、条件に合うリードに対する塩基の割合</param>
        /// <param name="p_短いリード群">先の組み立てに使っていない短いリード</param>
        /// <param name="p_短い割合">短いリードの、条件に合うリードに対する塩基の割合</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>先に組み上げた配列と、その後ろに足した配列 (深さと長さの大きい順)</returns>
        public static List<形を決めた配列> Get_短い分節を足した配列群(IReadOnlyList<形を決めた配列> p_配列群, LongReadSet p_集まり, double p_長い割合, List<byte[]> p_短いリード群, double p_短い割合, int p_スレッド数)
        {
            if (p_短いリード群.Count == 0)
            {
                return [.. p_配列群];
            }

            var l_短い集まり = new LongReadSet(p_短いリード群, p_スレッド数);
            var l_説明群 = p_配列群.Select(x => Get_説明できるか(l_短い集まり, x)).ToList();
            var l_疑わしい = Enumerable.Range(0, p_配列群.Count).Where(x => Is疑わしい(p_配列群, x, l_短い集まり)).ToHashSet();
            while (true)
            {
                var l_組んだ = Get_組んだ配列群([.. p_短いリード群.Where((_, x) => !l_説明群.Where((_, y) => !l_疑わしい.Contains(y)).Any(y => y[x]))], p_集まり, p_短い割合, p_スレッド数);
                var l_相手群 = l_疑わしい.ToDictionary(static x => x, x => Get_置き換える番号群(p_配列群[x], l_組んだ));
                if (l_相手群.Where(static x => x.Value.Count == 0).Select(static x => x.Key).ToList() is { Count: > 0 } l_組めない)
                {
                    // 短いリードから組み直せないものは、前の配列のまま残す
                    l_疑わしい.ExceptWith(l_組めない);
                    continue;
                }

                return Get_まとめた配列群(p_配列群, p_集まり, p_長い割合, l_組んだ, l_相手群);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 組んだ配列を、疑わしい配列と置き換えるか、深さが足りていれば後ろに足す
        /// </summary>
        /// <param name="p_配列群">先に組んだ配列</param>
        /// <param name="p_集まり">先に組むのに使ったリード</param>
        /// <param name="p_長い割合">そのリードを間引いた割合</param>
        /// <param name="p_組んだ">短いリードで組んだ配列と、間引く前に直した深さ</param>
        /// <param name="p_相手群">疑わしい配列の番号と、それを置き換える組んだ配列の番号</param>
        /// <returns>先に組んだ配列の順を保った配列</returns>
        private static List<形を決めた配列> Get_まとめた配列群(IReadOnlyList<形を決めた配列> p_配列群, LongReadSet p_集まり, double p_長い割合, List<(形を決めた配列 A_配列, double A_深さ)> p_組んだ, Dictionary<int, List<int>> p_相手群)
        {
            List<形を決めた配列> l_結果 = [.. p_配列群];
            if (p_組んだ.Count == 0)
            {
                return l_結果;
            }

            var l_本体の深さ = p_配列群.Where((x, y) => x.A_少数側 is null && !p_相手群.ContainsKey(y)).Select(x => Get_平均の深さ(p_集まり, x) / p_長い割合)
                .DefaultIfEmpty(p_組んだ.Max(static x => x.A_深さ)).Max();
            HashSet<int> l_使った = [];
            HashSet<int> l_除く = [];
            foreach (var (l_番号, l_相手) in p_相手群.OrderBy(static x => x.Key))
            {
                var l_先群 = l_相手.Where(x => !l_使った.Contains(x)).Take(1).ToList();
                if (l_先群.Count == 0)
                {
                    // 同じ分節の別のくっつき方なので、置き換えた配列だけを残す
                    _ = l_除く.Add(l_番号);
                    continue;
                }

                _ = l_使った.Add(l_先群[0]);
                var (l_配列, l_深さ) = p_組んだ[l_先群[0]];
                var l_比 = l_深さ / l_本体の深さ;
                l_結果[l_番号] = l_配列 with { A_混入 = new 混入の判定(p_配列群[l_番号].A_混入?.A_成分番号 ?? l_番号 + 1, l_比, l_比 < C_相対深さの下限, l_比 >= C_相対深さの下限) };
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 短い分節どうしがくっついたとみられる配列 {l_番号 + 1} を、短いリードで組んだ配列に置き換えた ({p_配列群[l_番号].A_配列.Length:N0} → {l_配列.A_配列.Length:N0} bp)"));
            }

            var l_成分 = p_配列群.Select(static x => x.A_混入?.A_成分番号 ?? 0).DefaultIfEmpty(0).Max();
            foreach (var (l_配列, l_深さ) in p_組んだ.Where((x, y) => !l_使った.Contains(y) && x.A_深さ >= C_相対深さの下限 * l_本体の深さ))
            {
                l_成分++;
                l_結果.Add(l_配列 with { A_混入 = new 混入の判定(l_成分, l_深さ / l_本体の深さ, false, true) });
            }

            // 除いた分だけ、少数側の親の番号を詰める
            List<形を決めた配列> l_残した = [.. l_結果.Where((_, x) => !l_除く.Contains(x))
                .Select(x => x.A_少数側 is { A_親番号: { } l_親 } l_印 ? x with { A_少数側 = l_印 with { A_親番号 = l_親 - l_除く.Count(y => y < l_親) } } : x)];
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 組み上げた配列に当たらない短いリードから {p_組んだ.Count} 本を組み、本体の深さの {C_相対深さの下限} 倍以上の {l_結果.Count - p_配列群.Count} 本を足した"));
            return l_残した;
        }

        /// <summary>
        /// 短い分節どうしがくっついた疑いがあるか (短いリードがほとんど通さない継ぎ目があるか)
        /// </summary>
        /// <param name="p_配列群">先に組んだ配列</param>
        /// <param name="p_番号">見る配列の番号</param>
        /// <param name="p_短い集まり">短いリード</param>
        /// <returns>疑いがあれば true</returns>
        private static bool Is疑わしい(IReadOnlyList<形を決めた配列> p_配列群, int p_番号, LongReadSet p_短い集まり)
        {
            // 少数側の親は、位置の印がずれるので替えない
            var l_配列 = p_配列群[p_番号];
            return l_配列.A_少数側 is null && l_配列.A_形 != 配列の形.環状 && l_配列.A_配列.Length <= C_調べる長さの上限
                && !p_配列群.Any(x => x.A_少数側?.A_親番号 == p_番号 + 1)
                && ChimericJunctionCutter.Get_切った断片群(p_短い集まり, LongSequence.Get_符号列(l_配列.A_配列), p_Is環: false, p_Is明らかだけ: true, p_Is同じ分節も: true).A_断片群 is not null;
        }

        /// <summary>
        /// 1 本だけで疑わしい配列のほとんどに繰り返し当たる、短いリードで組んだ配列の番号
        /// </summary>
        /// <remarks>長い分節の断片を寄せ集めて置き換えないよう、何本も合わせて覆うものは使わない</remarks>
        /// <param name="p_疑わしい">疑わしい配列</param>
        /// <param name="p_組んだ">短いリードで組んだ配列と深さ</param>
        /// <returns>深い順の番号</returns>
        private static List<int> Get_置き換える番号群(形を決めた配列 p_疑わしい, List<(形を決めた配列 A_配列, double A_深さ)> p_組んだ)
        {
            var l_対象 = LongSequence.Get_符号列(p_疑わしい.A_配列);
            var l_目印群 = Minimizer.Get_目印群(l_対象);
            return [.. p_組んだ.Index().OrderByDescending(static x => x.Item.A_深さ).Where(x => Is覆う(LongSequence.Get_符号列(x.Item.A_配列.A_配列))).Select(static x => x.Index)];

            bool Is覆う(byte[] p_配列)
            {
                // 組んだ配列の方を索引にして、疑わしい配列の中の何か所に当たるかを見る。1 か所だけなら、くっついたものではない
                var l_長さ群 = LongReadAssembler.Get_主な当たり(new MinimizerIndex(p_配列).Get_当たり群(0, l_目印群, l_対象.Length))
                    .Select(static x => x.A_リード終了 - x.A_リード開始).Where(static x => x >= C_繰り返しの長さの下限).ToList();
                return l_長さ群.Count >= 2 && l_長さ群.Sum() >= C_置き換える割合 * l_対象.Length;
            }
        }

        /// <summary>
        /// リードから短い分節を組む
        /// </summary>
        /// <param name="p_残り">先に組んだ配列で説明できない短いリード</param>
        /// <param name="p_集まり">先に組むのに使ったリード (切り分けたかを引き継ぐ)</param>
        /// <param name="p_短い割合">短いリードを間引いた割合</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>配列と、間引く前に直した深さ</returns>
        private static List<(形を決めた配列 A_配列, double A_深さ)> Get_組んだ配列群(List<byte[]> p_残り, LongReadSet p_集まり, double p_短い割合, int p_スレッド数)
        {
            if (p_残り.Count == 0)
            {
                return [];
            }

            var l_残りの集まり = new LongReadSet(p_残り, p_スレッド数) { A_Is継ぎ目で切る = p_集まり.A_Is継ぎ目で切る };
            var l_組んだ = LongReadAssembler.Get_組み上げた配列群(l_残りの集まり, C_配列の長さの下限);

            // 分節の端どうしがくっついた少数の配列が、その分節のリードで深く見えないよう、リードはいちばんよく当たる配列だけで数える
            var (_, l_当たり群) = LongReadAssembler.Get_割り当てた当たり群(l_残りの集まり, l_組んだ);
            return [.. l_組んだ.Select((x, y) => (x, l_当たり群[y].Sum(static z => (long)(z.A_対象終了 - z.A_対象開始)) / (double)x.A_配列.Length / p_短い割合))];
        }

        /// <summary>
        /// リードごとの、半分以上が配列に当たるか
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">先に組んだ配列</param>
        /// <returns>リードの番号の順</returns>
        private static bool[] Get_説明できるか(LongReadSet p_集まり, 形を決めた配列 p_配列)
        {
            var l_説明済み = new bool[p_集まり.A_リード群.Count];
            LongReadAssembler.V_説明済みにする(p_集まり, LongSequence.Get_符号列(p_配列.A_配列), p_配列.A_形 == 配列の形.環状, l_説明済み);
            return l_説明済み;
        }

        /// <summary>
        /// 配列に当たるリードの平均の深さ
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">配列</param>
        /// <returns>深さ</returns>
        private static double Get_平均の深さ(LongReadSet p_集まり, 形を決めた配列 p_配列)
        {
            var l_対象 = LongReadAssembler.Get_当てる対象(LongSequence.Get_符号列(p_配列.A_配列), p_配列.A_形 == 配列の形.環状);
            return p_集まり.Get_当たり群(l_対象).SelectMany(LongReadAssembler.Get_主な当たり).Sum(static x => (long)(x.A_対象終了 - x.A_対象開始)) / (double)p_配列.A_配列.Length;
        }

        #endregion
    }
}
