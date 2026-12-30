using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 環に閉じる unitig が、本当に環状のゲノムか、末端反復を持つ線状のゲノムが環に見えているだけかを決める
    /// </summary>
    /// <remarks>
    /// de Bruijn グラフでは、両端に同じ配列 (末端反復) を持つ線状のゲノムも、反復が 1 つに潰れて環に閉じる。
    /// これを環状と書くと、ゲノムの終わりと始まりを繋いだ誤結合になる。
    /// 線状の分子の端では断片の端が必ずそこに来るので、リードの始まり (5' 端) が一点に積み上がる。
    /// 左端では順鎖のリード、右端では逆鎖のリードが積み上がるので、両方を探して次のように決める (PhageTerm と同じ考え方)。
    /// - 積み上がりがない、または片方の鎖だけ: 環状 (片方だけなのは headful 型の環状順列で、環で表すのが普通)
    /// - 順鎖が a、逆鎖が c に積み上がる: a から c までの r 塩基が末端反復。線状のゲノムは a から 1 周と r 塩基
    /// - c が a のすぐ手前: 末端反復なしで a で切れる線状
    /// ただし Tn5 (Nextera) で作ったライブラリでは分子の端が残らず、線状のゲノムでも積み上がらない。
    /// そこでは両鎖とも積み上がりがないことは環状の根拠にならないので、深さの段差もなければ環状とは書かずに保留する
    /// (slur09 は T5 系で長い末端反復を持つはずだが、段差が出ず環状と書いていた)。誤った形より保留を選ぶ。
    /// </remarks>
    internal static class CircularGenomeResolver
    {
        #region 定数

        /// <summary>
        /// 環とみなす周長の下限 (k の倍数)
        /// </summary>
        private const int C_周長の下限の倍率 = 2;

        /// <summary>
        /// 積み上がりとみなすリードの始まりの数の下限
        /// </summary>
        public const long C_積み上がりの最小数 = 10L;

        /// <summary>
        /// 積み上がりとみなす、1 塩基あたりの平均に対する倍率
        /// </summary>
        public const double C_積み上がりの倍率 = 30D;

        /// <summary>
        /// 積み上がりとみなす、同じ鎖の 2 番目に多い位置に対する倍率 (積み上がりが 1 か所に絞れること)
        /// </summary>
        public const double C_2番目に対する倍率 = 3D;

        /// <summary>
        /// 環に閉じない配列の形を決めるのに要る長さ
        /// </summary>
        public const int C_線状と決める最短 = 1000;

        /// <summary>
        /// 環に閉じない配列の両端の同じ配列を、末端反復とみなす長さの下限 (偶然の一致は 4 の 9 乗分の 1)
        /// </summary>
        public const int C_両端の反復の下限 = 9;
        #endregion

        #region 公開メソッド

        /// <summary>
        /// unitig 群の形を決める
        /// </summary>
        /// <param name="p_unitig群">組み上げた unitig (閉路は 1 周と k-1 塩基の重なりつき)</param>
        /// <param name="p_kmerインデックス">組み上げに使った索引 (環の継ぎ目の分岐を確かめる)</param>
        /// <param name="p_ファイル群">組み上げに使ったリードのファイル</param>
        /// <param name="p_Is端の消えるライブラリ">分子の端が残らない作り方 (Tn5) のライブラリか</param>
        /// <param name="p_Isアンプリコン">タイル状のアンプリコンのデータか (リードの始まりはプライマーの位置に、深さはアンプリコンごとに決まるので、
        /// 環の形も混入の印も決めない。環は 1 周ぶんを topology=unresolved で書き、深さと成分の番号は書くが contamination=suspected は付けない)</param>
        /// <returns>形を決めた配列 (塩基列の辞書順)</returns>
        public static List<形を決めた配列> Get_形を決めた配列群(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_kmerインデックス, IReadOnlyList<(string A_パス, int A_Phredオフセット)> p_ファイル群, bool p_Is端の消えるライブラリ = false, bool p_Isアンプリコン = false)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            List<string> l_本体群 = [];
            List<bool> l_Is環 = [];
            List<bool> l_継ぎ目に枝 = [];
            foreach (var l_unitig in p_unitig群)
            {
                if (Is環に閉じる(l_unitig, l_k長) && Get_継ぎ目の様子(l_unitig, p_kmerインデックス) is { } l_Is枝あり)
                {
                    var l_回転済み = UnitigBuilder.Get_正規回転(l_unitig, l_k長);
                    l_本体群.Add(l_回転済み[..(l_回転済み.Length - (l_k長 - 1))]);
                    l_Is環.Add(true);
                    l_継ぎ目に枝.Add(l_Is枝あり);
                }
                else
                {
                    l_本体群.Add(l_unitig);
                    l_Is環.Add(false);
                    l_継ぎ目に枝.Add(false);
                }
            }

            var l_錨の長さ = Math.Min(l_k長, ReadStartCounter.C_錨の長さの上限);
            var l_始まり群 = ReadStartCounter.Get_リードの始まり(l_本体群, l_Is環, l_錨の長さ, p_ファイル群.Select(static x => x.A_パス));
            var l_判定群 = ContaminationMarker.Get_判定群(p_unitig群, [.. l_本体群.Select(static x => x.Length)], l_始まり群, l_k長);
            List<形を決めた配列> l_結果 = [];
            if (p_Isアンプリコン)
            {
                Logger.V_出力_そのまま("[Info] タイル状のアンプリコンのデータなので、環の形と混入の印は決めない (環は 1 周ぶんを topology=unresolved で書き、contamination=suspected は付けない)");
            }

            for (var l_番号 = 0; l_番号 < l_本体群.Count; l_番号++)
            {
                if (p_Isアンプリコン)
                {
                    var l_判定 = l_判定群[l_番号];
                    l_結果.Add(new 形を決めた配列(l_本体群[l_番号], l_Is環[l_番号] ? 配列の形.保留 : 配列の形.断片) { A_混入 = l_判定 with { A_Is混入の疑い = false } });
                    continue;
                }

                var l_形 = l_Is環[l_番号] ? Get_形を決めた環の全体(l_本体群[l_番号], l_始まり群[l_番号], l_継ぎ目に枝[l_番号], p_Is端の消えるライブラリ) : Get_形を決めた線(l_本体群[l_番号], l_始まり群[l_番号].A_順鎖, l_始まり群[l_番号].A_逆鎖);
                l_結果.Add(l_形 with { A_混入 = l_判定群[l_番号] });
            }

            var l_環状の数 = l_結果.Count(static x => x.A_形 == 配列の形.環状);
            if (l_環状の数 > 0)
            {
                Logger.V_出力(メッセージID.環状と判定, l_環状の数);
            }

            l_結果.Sort(static (x, y) => string.CompareOrdinal(x.A_配列, y.A_配列));
            for (var l_番号 = 0; l_番号 < l_結果.Count; l_番号++)
            {
                if (l_結果[l_番号].A_Is両端で決めた)
                {
                    Logger.V_出力(メッセージID.両端で線状と判定, l_結果[l_番号].A_配列.Length);
                    continue;
                }

                switch (l_結果[l_番号].A_形)
                {
                    case 配列の形.末端反復:
                        Logger.V_出力(l_結果[l_番号].A_Is深さで決めた ? メッセージID.末端反復を深さで判定 : メッセージID.末端反復と判定, l_結果[l_番号].A_配列.Length, l_結果[l_番号].A_末端反復長);
                        break;
                    case 配列の形.線状:
                        Logger.V_出力(メッセージID.末端で切った, l_結果[l_番号].A_配列.Length);
                        break;
                    case 配列の形.保留:
                        Logger.V_出力(l_結果[l_番号].A_Is継ぎ目に枝 ? メッセージID.継ぎ目に枝があり保留 : l_結果[l_番号].A_Is端の消えるライブラリ ? メッセージID.端の消えるライブラリで保留 : メッセージID.環の判定保留, l_結果[l_番号].A_配列.Length);
                        break;
                    default:
                        break;
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 環の 1 周の形を、端の積み上がり、継ぎ目の枝、深さの段差から決める
        /// </summary>
        /// <param name="p_本体">環の 1 周 (重なりなし)</param>
        /// <param name="p_始まり">環の上のリードの始まり (元のリード)</param>
        /// <param name="p_Is継ぎ目に枝">継ぎ目に短い行き止まりの枝があるか</param>
        /// <param name="p_Is端の消えるライブラリ">分子の端が残らない作り方 (Tn5) のライブラリか (積み上がりがなくても環状とは決めない)</param>
        /// <returns>形を決めた配列</returns>
        public static 形を決めた配列 Get_形を決めた環の全体(string p_本体, リードの始まり p_始まり, bool p_Is継ぎ目に枝, bool p_Is端の消えるライブラリ = false)
        {
            var l_形 = Get_形を決めた環(p_本体, p_始まり.A_順鎖, p_始まり.A_逆鎖);
            var l_Is積み上がりなし = Get_積み上がりの位置(p_始まり.A_順鎖) is null && Get_積み上がりの位置(p_始まり.A_逆鎖) is null;
            var l_段差 = l_Is積み上がりなし ? TerminalRepeatDepthDetector.Get_末端反復(p_始まり.Get_両鎖()) : null;
            Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 環 {p_本体.Length} bp の積み上がり: 順鎖 {Get_積み上がりの内訳(p_始まり.A_順鎖)}、逆鎖 {Get_積み上がりの内訳(p_始まり.A_逆鎖)}、継ぎ目の枝 {(p_Is継ぎ目に枝 ? "あり" : "なし")}、深さの段差 {l_段差?.A_内訳 ?? "-"}"));
            if (l_段差?.A_始まり is { } l_a)
            {
                var l_回転済み = string.Concat(p_本体.AsSpan(l_a), p_本体.AsSpan(0, l_a));
                return new 形を決めた配列(l_回転済み + l_回転済み[..l_段差.A_長さ], 配列の形.末端反復, l_段差.A_長さ, p_Is継ぎ目に枝, A_Is深さで決めた: true);
            }

            if (p_Is継ぎ目に枝 && l_形.A_形 == 配列の形.環状)
            {
                return new 形を決めた配列(l_形.A_配列, 配列の形.保留, A_Is継ぎ目に枝: true);
            }

            // 片方の鎖の積み上がり (headful 型の詰め始め) は環状順列の根拠になるが、両鎖とも積み上がりがないのは Tn5 では根拠にならない
            return p_Is端の消えるライブラリ && l_Is積み上がりなし && l_形.A_形 == 配列の形.環状 ? new 形を決めた配列(l_形.A_配列, 配列の形.保留, A_Is端の消えるライブラリ: true) : l_形;
        }

        /// <summary>
        /// unitig が環に閉じるか (末尾の k-1 塩基が先頭の k-1 塩基と同じで、周長が十分ある)
        /// </summary>
        /// <param name="p_unitig">unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>環に閉じるなら真</returns>
        public static bool Is環に閉じる(string p_unitig, int p_k長)
        {
            var l_周長 = p_unitig.Length - (p_k長 - 1);
            return l_周長 >= C_周長の下限の倍率 * p_k長 && p_unitig.AsSpan(0, p_k長 - 1).SequenceEqual(p_unitig.AsSpan(l_周長));
        }

        /// <summary>
        /// 1 周の本体と、両鎖のリードの始まりの数から形を決める
        /// </summary>
        /// <param name="p_本体">環の 1 周 (重なりなし)</param>
        /// <param name="p_順鎖の始まり">位置ごとの、順鎖のリードの 5' 端の数</param>
        /// <param name="p_逆鎖の始まり">位置ごとの、逆鎖のリードの 5' 端の数</param>
        /// <returns>形を決めた配列</returns>
        public static 形を決めた配列 Get_形を決めた環(string p_本体, long[] p_順鎖の始まり, long[] p_逆鎖の始まり)
        {
            var l_周長 = p_本体.Length;
            var l_左端 = Get_積み上がりの位置(p_順鎖の始まり);
            var l_右端 = Get_積み上がりの位置(p_逆鎖の始まり);
            if (l_左端 is not { } l_a || l_右端 is not { } l_c)
            {
                return new 形を決めた配列(p_本体, 配列の形.環状);
            }

            var l_回転済み = string.Concat(p_本体.AsSpan(l_a), p_本体.AsSpan(0, l_a));
            var l_反復長 = (l_c - l_a + 1 + l_周長) % l_周長;
            if (l_反復長 == 0)
            {
                return new 形を決めた配列(l_回転済み, 配列の形.線状);
            }

            return l_反復長 * 2 <= l_周長 ? new 形を決めた配列(l_回転済み + l_回転済み[..l_反復長], 配列の形.末端反復, l_反復長) : new 形を決めた配列(p_本体, 配列の形.保留);
        }

        /// <summary>
        /// 環に閉じなかった配列の形を決める。順鎖の始まりが先頭に、逆鎖の始まりが末尾に、ちょうど積み上がるときだけ線状とする
        /// </summary>
        /// <remarks>
        /// 途中で切れた断片の端には、どちらの鎖の始まりも積み上がらない。片端だけの積み上がりは、偶然の偏りと見分けられないので使わない。
        /// </remarks>
        /// <param name="p_配列">配列</param>
        /// <param name="p_順鎖の始まり">位置ごとの、順鎖のリードの 5' 端の数</param>
        /// <param name="p_逆鎖の始まり">位置ごとの、逆鎖のリードの 5' 端の数</param>
        /// <returns>形を決めた配列 (配列そのものは変えない)</returns>
        public static 形を決めた配列 Get_形を決めた線(string p_配列, long[] p_順鎖の始まり, long[] p_逆鎖の始まり)
        {
            if (p_配列.Length < C_線状と決める最短 || Get_積み上がりの位置(p_順鎖の始まり) is not 0 || Get_積み上がりの位置(p_逆鎖の始まり) != p_配列.Length - 1)
            {
                return new 形を決めた配列(p_配列, 配列の形.断片);
            }

            for (var l_長さ = p_配列.Length / 2; l_長さ >= C_両端の反復の下限; l_長さ--)
            {
                if (p_配列.AsSpan(0, l_長さ).SequenceEqual(p_配列.AsSpan(p_配列.Length - l_長さ)))
                {
                    return new 形を決めた配列(p_配列, 配列の形.末端反復, l_長さ) { A_Is両端で決めた = true };
                }
            }

            return new 形を決めた配列(p_配列, 配列の形.線状) { A_Is両端で決めた = true };
        }

        /// <summary>
        /// リードの始まりが一点に積み上がっている位置を返す
        /// </summary>
        /// <param name="p_始まりの数">位置ごとのリードの 5' 端の数</param>
        /// <returns>積み上がりの位置、なければ null</returns>
        public static int? Get_積み上がりの位置(long[] p_始まりの数)
        {
            if (p_始まりの数.Length == 0)
            {
                return null;
            }

            var l_最大の位置 = 0;
            var l_合計 = 0L;
            for (var l_位置 = 0; l_位置 < p_始まりの数.Length; l_位置++)
            {
                l_合計 += p_始まりの数[l_位置];
                if (p_始まりの数[l_位置] > p_始まりの数[l_最大の位置])
                {
                    l_最大の位置 = l_位置;
                }
            }

            var l_最大 = p_始まりの数[l_最大の位置];
            var l_2番目 = 0L;
            for (var l_位置 = 0; l_位置 < p_始まりの数.Length; l_位置++)
            {
                if (l_位置 != l_最大の位置)
                {
                    l_2番目 = Math.Max(l_2番目, p_始まりの数[l_位置]);
                }
            }

            var l_平均 = (double)l_合計 / p_始まりの数.Length;
            return l_最大 >= C_積み上がりの最小数 && l_最大 >= C_積み上がりの倍率 * l_平均 && l_最大 >= C_2番目に対する倍率 * l_2番目 ? l_最大の位置 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 環の継ぎ目 (先頭の k-mer へ戻るところ) が分岐しているかを調べる (短い行き止まりの枝は分岐とみなさない)
        /// </summary>
        /// <remarks>
        /// 線状のゲノムの端の近くには、折り返しの断片のように本道と配列の違う短い枝が残ることがあり、枝刈りでは消えない。
        /// 行き止まりの枝は別の場所へ続かないので、形の判定を止める理由にはならない (形を決めるだけで、何も繋がない)。
        /// ただし分子の端の名残かもしれないので、端の積み上がりがないときに環状とは決めない。
        /// 長い枝や合流する枝は反復を通る道かもしれないので、そのときは判定しない。
        /// </remarks>
        /// <param name="p_unitig">環に閉じる unitig</param>
        /// <param name="p_kmerインデックス">組み上げに使った索引</param>
        /// <returns>環の道のほかに道がなければ false、ほかは短い行き止まりだけなら true、それ以外の分岐があれば null</returns>
        private static bool? Get_継ぎ目の様子(string p_unitig, TrustedKmerIndex p_kmerインデックス)
        {
            var l_k長 = p_kmerインデックス.A_k長;
            var l_先頭 = Util.V_変換_塩基列(p_unitig[..l_k長]);
            var l_末尾 = Util.V_変換_塩基列(p_unitig[^l_k長..]);
            var l_候補 = new byte[l_k長];
            var l_Is枝あり = false;
            for (var l_塩基 = Consts.塩基ID.A; l_塩基 <= Consts.塩基ID.T; l_塩基++)
            {
                l_候補[0] = l_塩基;
                l_先頭.AsSpan(0, l_k長 - 1).CopyTo(l_候補.AsSpan(1));
                if (p_kmerインデックス.Haskmer(l_候補) && !l_候補.AsSpan().SequenceEqual(l_末尾))
                {
                    if (!TipClipper.Is短い行き止まり(p_kmerインデックス, Util.V_逆相補(l_候補.AsSpan()).ToArray()))
                    {
                        return null;
                    }

                    l_Is枝あり = true;
                }

                l_末尾.AsSpan(1).CopyTo(l_候補);
                l_候補[^1] = l_塩基;
                if (p_kmerインデックス.Haskmer(l_候補) && !l_候補.AsSpan().SequenceEqual(l_先頭))
                {
                    if (!TipClipper.Is短い行き止まり(p_kmerインデックス, l_候補))
                    {
                        return null;
                    }

                    l_Is枝あり = true;
                }
            }

            return l_Is枝あり;
        }

        /// <summary>
        /// 積み上がりの判定に使う数 (最大、平均、2 番目) を書き出し用の文にする (しきい値との余裕を確かめるため)
        /// </summary>
        /// <param name="p_始まりの数">位置ごとのリードの 5' 端の数</param>
        /// <returns>内訳の文</returns>
        private static string Get_積み上がりの内訳(long[] p_始まりの数)
        {
            if (p_始まりの数.Length == 0)
            {
                return "-";
            }

            var l_並べた = p_始まりの数.OrderDescending().ToArray();
            var l_2番目 = l_並べた.Length > 1 ? l_並べた[1] : 0L;
            return FormattableString.Invariant($"最大 {l_並べた[0]} (位置 {Array.IndexOf(p_始まりの数, l_並べた[0])})、平均 {p_始まりの数.Average():F2}、2 番目 {l_2番目}");
        }

        #endregion
    }
}
