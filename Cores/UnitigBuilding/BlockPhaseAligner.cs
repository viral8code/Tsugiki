using System.Text;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 段をまたいで隣り合う相のブロックの連鎖を元のリードで見直し、本体を同じ株の道にそろえる
    /// </summary>
    /// <remarks>
    /// バブル・もつれ・広いもつれ・浅いバブルは別々の段で通すので、種類の違うものが隣り合うと、リードがそろっていても別々に多い道を選び、本体が実在しない株の組み合わせになる。
    /// 繋ぐ段がすべて済んだ後に、隣り合うブロックの違いを両方読む断片 (リード対) を数え、2 つの株にきれいに分かれる所だけを見直す。
    /// 少数側が 2 本以上あるブロックは、本体の道か、それ以外かの 2 つにまとめて見る。2 つに割れない所は決められないので変えない。そろえたブロックでは、今までの本体の道を少数側として残す (潰さず切る)。
    /// 2 つの株が半々に近いブロックは、断片が少なくても、食い違いのない断片の示す株にそろえる (何もしなければ、どちらの株が本体になるかは偶然で決まる)。この弱い繋がりだけでは、同じ相のブロックとは書かない。
    /// </remarks>
    internal static class BlockPhaseAligner
    {
        #region 定数

        /// <summary>
        /// 違いの前後に付けて、枝を見分ける窓にする塩基の数
        /// </summary>
        public const int C_窓の余白 = 15;

        /// <summary>
        /// 見る組の、違いどうしの間隔の上限 (塩基)
        /// </summary>
        public const int C_間隔の上限 = 2_000;

        /// <summary>
        /// 平均リード長を見る対の数
        /// </summary>
        private const int C_長さを見る対の数 = 1_000;

        /// <summary>
        /// 一度に並列に照合する断片の数
        /// </summary>
        private const int C_まとめる数 = 8_192;

        /// <summary>
        /// リード 2 の位置に足す数 (リード 1 の位置と分けるため)
        /// </summary>
        private const int C_リード2の位置 = 1_000_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 隣り合う相のブロックで本体が別々の株を繋いでいれば、断片の多い株の道へそろえる
        /// </summary>
        /// <param name="p_unitig群">繋ぐ段がすべて済んだ配列 (そろえたらここが変わる)</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <param name="p_ライブラリ群">間引く前のリードのライブラリ</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <param name="p_所の一覧群">配列の中の所を、配列そのもので覚えている一覧 (そろえた所を含むものは、ここで書き換える)</param>
        /// <returns>泡の記録 (そろえる所がなければ、渡したもののまま)</returns>
        public static List<変異の泡> Get_そろえた変異(ref List<string> p_unitig群, List<変異の泡> p_変異群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_スレッド数, params List<string>[] p_所の一覧群)
        {
            var l_ブロック群 = Get_ブロック群(p_unitig群, p_変異群);
            var l_組群 = Enumerable.Range(0, Math.Max(0, l_ブロック群.Count - 1)).Where(x => Is見る組(l_ブロック群[x], l_ブロック群[x + 1])).ToList();
            if (p_ライブラリ群.Count == 0 || l_組群.Count == 0)
            {
                return p_変異群;
            }

            var l_平均リード長 = FastqReader.Get_全ペア塩基列(p_ライブラリ群).Take(C_長さを見る対の数).SelectMany(static x => new[] { x.A_順リード.Length, x.A_逆リード.Length, }).Where(static x => x > 0).DefaultIfEmpty(0).Average();
            var l_表 = Get_窓の表(l_ブロック群, [.. l_組群.SelectMany(static x => new[] { x, x + 1, }).Distinct()], BubblePhaser.C_窓の割合 * l_平均リード長, p_unitig群);

            // どちらかが半々に近い、道が 2 本ずつの組は、端の違いだけでなく、ブロックの中のどの違いを読む断片も数えておく
            List<int> l_弱い組群 = [.. l_組群.Where(x => (l_ブロック群[x].A_Is同点 || l_ブロック群[x + 1].A_Is同点) && l_ブロック群[x].A_少数側群.Count == 1 && l_ブロック群[x + 1].A_少数側群.Count == 1)];
            V_全体の窓を足す(l_表, l_ブロック群, [.. l_弱い組群.SelectMany(static x => new[] { x, x + 1, }).Distinct()], p_unitig群);
            var (l_数え, l_弱い数え) = Get_数え(l_表, l_組群, l_弱い組群, p_ライブラリ群, p_スレッド数);

            foreach (var (l_番, l_組) in l_数え.OrderBy(static x => x.Key))
            {
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 相のブロック {l_ブロック群[l_番].A_番号} と {l_ブロック群[l_番 + 1].A_番号} の道の組ごとの断片 {string.Join(' ', l_組.A_数.OrderBy(static x => x.Key).Select(static x => $"{x.Key.A_前}-{x.Key.A_次}:{x.Value}"))} (間隔 {l_ブロック群[l_番 + 1].A_始まり - l_ブロック群[l_番].A_終わり}, 位置 {l_組.A_位置.Count}, 向き {l_組.A_順の数}:{l_組.A_逆の数})"));
            }

            // 連鎖の取れる組が続く所を鎖にし、本体が 2 つの株にまたがる鎖だけをそろえる
            Dictionary<int, int> l_入れ替え = [];
            Dictionary<int, (int A_少数側, int A_番号, double A_通す数, double A_残す数)> l_まとめ = [];
            Dictionary<int, (double A_断片の合計, int A_番号の合計)> l_決めた鎖 = [];
            List<鎖の要素> l_鎖 = [];
            for (var l_番 = 0; l_番 < l_ブロック群.Count; l_番++)
            {
                var l_組 = l_数え.GetValueOrDefault(l_番);
                var l_強い = l_組 is null ? null : Get_つながり(l_組);
                var l_弱い = l_強い is null && l_弱い数え.TryGetValue(l_番, out var l_弱い組) ? Get_弱いつながり(l_弱い組) : null;
                if ((l_強い ?? l_弱い) is not { } l_つながり)
                {
                    V_締める();
                    continue;
                }

                if (l_弱い is not null)
                {
                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] 相のブロック {l_ブロック群[l_番].A_番号} と {l_ブロック群[l_番 + 1].A_番号} は、少ない断片の並びに従う ({string.Join(' ', l_弱い数え[l_番].A_数.OrderBy(static x => x.Key).Select(static x => $"{x.Key.A_前}-{x.Key.A_次}:{x.Value}"))})"));
                }

                if (l_鎖.Count > 0 && l_鎖[^1].A_少数側 != l_つながり.A_前の少数側)
                {
                    V_締める();
                }

                if (l_鎖.Count == 0)
                {
                    l_鎖.Add(new 鎖の要素(l_番, l_つながり.A_前の少数側, false, false));
                }

                l_鎖.Add(new 鎖の要素(l_番 + 1, l_つながり.A_次の少数側, l_鎖[^1].A_Is別の株 != l_つながり.A_Is食い違う, l_強い is null));
            }

            V_締める();
            return l_入れ替え.Count == 0 ? p_変異群 : Get_書き換えた変異(p_unitig群, p_変異群, l_ブロック群, l_入れ替え, l_まとめ, p_所の一覧群);

            void V_締める()
            {
                if (l_鎖.Any(static x => x.A_Is別の株))
                {
                    var l_合計 = Get_株の合計(l_鎖);

                    // 同じ数なら、入れ替えるブロックの少ない株
                    var l_別の数 = l_鎖.Count(static x => x.A_Is別の株);
                    var l_Is別の株を通す = l_合計[1] > l_合計[0] || (l_合計[1] == l_合計[0] && l_別の数 > l_鎖.Count - l_別の数);
                    var (l_断片の合計, l_番号の合計) = (l_合計.Sum(), l_鎖.Sum(x => l_ブロック群[x.A_ブロック].A_番号));
                    foreach (var (l_番, l_少数側, l_Is別の株, _) in l_鎖)
                    {
                        // 2 つの鎖に入るブロックは、断片の多い鎖に従う (見る順番、つまり配列の向きで結果を変えない)
                        if (l_決めた鎖.TryGetValue(l_番, out var l_先) && (l_先.A_断片の合計 > l_断片の合計 || (l_先.A_断片の合計 == l_断片の合計 && l_先.A_番号の合計 <= l_番号の合計)))
                        {
                            continue;
                        }

                        l_決めた鎖[l_番] = (l_断片の合計, l_番号の合計);
                        _ = l_入れ替え.Remove(l_番);

                        // 番号と断片の数は、弱い繋がりをまたいでまとめない
                        var l_区間 = Get_強い区間(l_番);
                        var l_区間の合計 = Get_株の合計(l_区間);
                        l_まとめ[l_番] = (l_少数側, l_区間.Min(x => l_ブロック群[x.A_ブロック].A_番号), l_区間の合計[l_Is別の株を通す ? 1 : 0], l_区間の合計[l_Is別の株を通す ? 0 : 1]);
                        if (l_Is別の株 != l_Is別の株を通す)
                        {
                            l_入れ替え[l_番] = l_少数側;
                        }
                    }

                    Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] 隣り合う相のブロック {string.Join(',', l_鎖.Select(x => l_ブロック群[x.A_ブロック].A_番号))} の連鎖を見直し、{l_鎖.Count(x => x.A_Is別の株 != l_Is別の株を通す)} 個で本体と少数側を入れ替えて同じ株にそろえた (通した株 {l_合計.Max():F0}, 残した株 {l_合計.Min():F0})"));
                }

                l_鎖.Clear();
            }

            // 株ごとの断片の合計。株 0 は、鎖の最初のブロックで本体になっている株
            double[] Get_株の合計(List<鎖の要素> p_要素群)
            {
                var l_合計 = new double[2];
                foreach (var (l_番, l_少数側, l_Is別の株, _) in p_要素群)
                {
                    l_合計[l_Is別の株 ? 1 : 0] += l_ブロック群[l_番].A_本体の数;
                    l_合計[l_Is別の株 ? 0 : 1] += l_ブロック群[l_番].A_少数側群[l_少数側].A_数;
                }

                return l_合計;
            }

            // 鎖の中で、弱い繋がりをまたがずに届く所
            List<鎖の要素> Get_強い区間(int p_番)
            {
                var l_位置 = l_鎖.FindIndex(x => x.A_ブロック == p_番);
                var l_始まり = l_鎖.FindLastIndex(l_位置, static x => x.A_Is弱い);
                var l_終わり = l_鎖.FindIndex(l_位置 + 1, static x => x.A_Is弱い);
                return l_鎖[Math.Max(0, l_始まり)..(l_終わり < 0 ? l_鎖.Count : l_終わり)];
            }
        }

        /// <summary>
        /// 隣り合う 2 つのブロックの断片の数えから、2 つの株にきれいに分かれ、どちらかの株がそれぞれのブロックの本体を持つかを決める
        /// </summary>
        /// <param name="p_数え">道の組ごとの断片の数え (道 0 が本体)</param>
        /// <returns>それぞれのブロックで本体と組になる少数側の番号 (0 から) と、本体どうしが別々の株か。決められなければ null</returns>
        public static (int A_前の少数側, int A_次の少数側, bool A_Is食い違う)? Get_つながり(道の組の数え p_数え)
        {
            // 少数側が 2 本以上あれば 1 つにまとめ、本体の道か、それ以外かの 2 つずつで見る
            var l_数 = p_数え.A_数;
            var l_形 = new int[2, 2];
            foreach (var ((l_前, l_次), l_値) in l_数)
            {
                l_形[Math.Min(l_前, 1), Math.Min(l_次, 1)] += l_値;
            }

            if (BubblePhaser.Get_連鎖(l_形, p_数え.A_位置.Count, p_数え.A_順の数, p_数え.A_逆の数) is not { } l_Is食い違う)
            {
                return null;
            }

            // 組になる少数側は、断片の最も多いもの (同じ数なら番号の若いもの)
            var (l_前の道, l_次の道) = l_Is食い違う
                ? (Get_最多(static x => x.A_次 == 0).A_前, Get_最多(static x => x.A_前 == 0).A_次)
                : Get_最多(static x => x.A_前 > 0 && x.A_次 > 0);
            var l_Is足りる = l_Is食い違う
                ? Math.Min(l_数[(l_前の道, 0)], l_数[(0, l_次の道)]) >= BubblePhaser.C_対角の各形の下限
                : l_数[(l_前の道, l_次の道)] >= BubblePhaser.C_対角の各形の下限;
            return l_Is足りる ? (l_前の道 - 1, l_次の道 - 1, l_Is食い違う) : null;

            (int A_前, int A_次) Get_最多(Func<(int A_前, int A_次), bool> p_条件)
            {
                return l_数.Where(x => x.Key != (0, 0) && p_条件(x.Key)).OrderByDescending(static x => x.Value).ThenBy(static x => x.Key).First().Key;
            }
        }

        /// <summary>
        /// 連鎖と認めるほど断片のない組で、少ない断片が示す並びを決める (どちらかのブロックで 2 つの株が半々に近いときだけ使う)
        /// </summary>
        /// <remarks>
        /// 半々に近ければ、どちらの株が本体になったかは偶然で決まっている。株をまたいだ断片は 1% に満たないので、1 本でも、従う方が偶然より当たる。
        /// </remarks>
        /// <param name="p_数え">道が 2 本ずつの組の、道の組ごとの断片の数え (道 0 が本体)</param>
        /// <returns><see cref="Get_つながり"/> と同じ形。断片の 9 割以上が同じ並びでなければ null</returns>
        public static (int A_前の少数側, int A_次の少数側, bool A_Is食い違う)? Get_弱いつながり(道の組の数え p_数え)
        {
            var l_合計 = p_数え.A_数.Values.Sum();
            var l_食い違い = p_数え.A_数.Where(static x => x.Key.A_前 != x.Key.A_次).Sum(static x => x.Value);
            return l_合計 > 0 && Math.Max(l_食い違い, l_合計 - l_食い違い) >= BubblePhaser.C_対角の割合の下限 * l_合計 ? (0, 0, l_食い違い > l_合計 - l_食い違い) : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 相のブロックの記録を、配列の中の位置の順に並べる
        /// </summary>
        /// <param name="p_unitig群">配列</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <returns>ブロック (配列の番号、違う所の始まりの順)</returns>
        private static List<ブロック> Get_ブロック群(List<string> p_unitig群, List<変異の泡> p_変異群)
        {
            List<ブロック> l_結果 = [];
            foreach (var l_組 in p_変異群.Select((x, i) => (A_泡: x, A_番: i)).Where(static x => x.A_泡.A_Is通した && x.A_泡.A_相のブロック is not null).GroupBy(static x => (x.A_泡.A_相のブロック, x.A_泡.A_多数側の道)))
            {
                if (Get_場所(p_unitig群, l_組.Key.A_多数側の道) is not { } l_場所)
                {
                    continue;
                }

                var l_本体 = l_場所.A_Is逆 ? Util.V_逆相補(l_組.Key.A_多数側の道) : l_組.Key.A_多数側の道;
                List<少数側の道> l_少数側群 = [.. l_組.Select(x => new 少数側の道(x.A_番, l_場所.A_Is逆 ? Util.V_逆相補(x.A_泡.A_少数側の道) : x.A_泡.A_少数側の道, x.A_泡.A_少数側の深さ))];
                var (l_頭, l_尾) = (int.MaxValue, int.MaxValue);
                foreach (var l_少数側 in l_少数側群)
                {
                    var (l_同じ頭, l_同じ尾) = Get_同じ端(l_本体, l_少数側.A_配列);
                    (l_頭, l_尾) = (Math.Min(l_頭, l_同じ頭), Math.Min(l_尾, l_同じ尾));
                }

                if (l_頭 >= C_窓の余白 && l_尾 >= C_窓の余白)
                {
                    l_結果.Add(new ブロック(l_場所.A_配列, l_場所.A_位置, l_組.Key.A_相のブロック!.Value, l_本体, l_頭, l_尾, l_組.First().A_泡.A_多数側の深さ, l_少数側群));
                }
            }

            return [.. l_結果.OrderBy(static x => x.A_配列).ThenBy(static x => x.A_始まり).ThenBy(static x => x.A_番号)];
        }

        /// <summary>
        /// 道を含む配列と、その位置を探す
        /// </summary>
        /// <param name="p_unitig群">配列</param>
        /// <param name="p_道">道</param>
        /// <returns>配列の番号、位置、道の向きが逆か (なければ null)</returns>
        private static (int A_配列, int A_位置, bool A_Is逆)? Get_場所(List<string> p_unitig群, string p_道)
        {
            var l_逆 = Util.V_逆相補(p_道);
            for (var l_番 = 0; l_番 < p_unitig群.Count; l_番++)
            {
                if (p_unitig群[l_番].Length < p_道.Length)
                {
                    continue;
                }

                var l_位置 = p_unitig群[l_番].IndexOf(p_道, StringComparison.Ordinal);
                if (l_位置 >= 0)
                {
                    return (l_番, l_位置, false);
                }

                l_位置 = p_unitig群[l_番].IndexOf(l_逆, StringComparison.Ordinal);
                if (l_位置 >= 0)
                {
                    return (l_番, l_位置, true);
                }
            }

            return null;
        }

        /// <summary>
        /// 2 本の道の、同じ頭の長さと、それと重ならない同じ尾の長さ
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>頭の長さと尾の長さ</returns>
        private static (int A_頭, int A_尾) Get_同じ端(string p_道1, string p_道2)
        {
            var l_短い = Math.Min(p_道1.Length, p_道2.Length);
            var l_頭 = p_道1.AsSpan().CommonPrefixLength(p_道2);
            var l_尾 = 0;
            while (l_尾 < l_短い - l_頭 && p_道1[^(l_尾 + 1)] == p_道2[^(l_尾 + 1)])
            {
                l_尾++;
            }

            return (l_頭, l_尾);
        }

        /// <summary>
        /// 連鎖を見る組か (同じ配列の上で、違いどうしが窓より離れ、上限より近い)
        /// </summary>
        /// <param name="p_前">前のブロック</param>
        /// <param name="p_次">次のブロック</param>
        /// <returns>見るなら真</returns>
        private static bool Is見る組(ブロック p_前, ブロック p_次)
        {
            return p_前.A_配列 == p_次.A_配列 && p_次.A_始まり - p_前.A_終わり >= BubblePhaser.C_窓の長さ && p_次.A_始まり - p_前.A_終わり <= C_間隔の上限;
        }

        /// <summary>
        /// ブロックの道を見分ける窓の表を作る (配列の中に 2 回以上出る窓のある側は使わない)
        /// </summary>
        /// <param name="p_ブロック群">ブロック</param>
        /// <param name="p_使う番号群">組に入るブロックの番号</param>
        /// <param name="p_丸ごとの上限">違う所を丸ごと 1 つの窓にする長さの上限</param>
        /// <param name="p_unitig群">配列</param>
        /// <returns>窓の頭の値 → 窓</returns>
        private static Dictionary<ulong, List<窓>> Get_窓の表(List<ブロック> p_ブロック群, List<int> p_使う番号群, double p_丸ごとの上限, List<string> p_unitig群)
        {
            Dictionary<ulong, List<窓>> l_表 = new(KmerComparer.S_共通);
            foreach (var l_番 in p_使う番号群)
            {
                var l_ブロック = p_ブロック群[l_番];
                List<string> l_道群 = [l_ブロック.A_本体, .. l_ブロック.A_少数側群.Select(static x => x.A_配列)];
                var l_Is丸ごと = l_道群.Max(static x => x.Length) - l_ブロック.A_頭 - l_ブロック.A_尾 + (2 * C_窓の余白) <= p_丸ごとの上限;
                foreach (var l_側 in new[] { 窓の側.左, 窓の側.右, })
                {
                    // 端の窓だけで本体とほかの道を見分けられればそれを使う (丸ごと含むリードは、違う所が長いほど少ない)
                    List<string> l_端群 = [.. l_道群.Select(x => l_側 == 窓の側.左 ? x.Substring(l_ブロック.A_頭 - C_窓の余白, BubblePhaser.C_窓の長さ) : x.Substring(x.Length - l_ブロック.A_尾 + C_窓の余白 - BubblePhaser.C_窓の長さ, BubblePhaser.C_窓の長さ))];
                    if (l_端群.Skip(1).Contains(l_端群[0], StringComparer.Ordinal))
                    {
                        if (!l_Is丸ごと)
                        {
                            continue;
                        }

                        // 違う所が片方の道で空になる挿入・欠失でも、窓の長さを下回らないようにする
                        l_端群 = [.. l_道群.Select(x => x[(l_ブロック.A_頭 - C_窓の余白)..Math.Min(x.Length, Math.Max(x.Length - l_ブロック.A_尾 + C_窓の余白, l_ブロック.A_頭 - C_窓の余白 + BubblePhaser.C_窓の長さ))])];
                    }

                    // 端の窓が同じ少数側どうしは、断片の多いもので代表させる
                    foreach (var l_同じ in Enumerable.Range(0, l_道群.Count).GroupBy(x => l_端群[x], StringComparer.Ordinal))
                    {
                        var l_道 = l_同じ.OrderByDescending(x => x == 0 ? double.MaxValue : l_ブロック.A_少数側群[x - 1].A_数).ThenBy(static x => x).First();
                        V_窓を足す(l_表, new 窓(l_番, l_側, l_道, l_同じ.Key, true));
                    }
                }
            }

            Dictionary<(int, 窓の側, int), int> l_回数 = [];
            foreach (var l_当たり in p_unitig群.SelectMany(x => Get_当たり(l_表, x)))
            {
                var l_鍵 = (l_当たり.A_窓.A_ブロック, l_当たり.A_窓.A_側, l_当たり.A_窓.A_道);
                l_回数[l_鍵] = l_回数.GetValueOrDefault(l_鍵) + 1;
            }

            var l_使わない = l_回数.Where(static x => x.Value > 1).Select(static x => (x.Key.Item1, x.Key.Item2)).ToHashSet();
            foreach (var l_窓群 in l_表.Values)
            {
                _ = l_窓群.RemoveAll(x => l_使わない.Contains((x.A_ブロック, x.A_側)));
            }

            return l_表;
        }

        /// <summary>
        /// ブロックの 2 本の道の、片方だけにある窓をすべて表に足す (配列の中に 2 回以上出る窓は使わない)
        /// </summary>
        /// <param name="p_表">窓の表 (ここが変わる)</param>
        /// <param name="p_ブロック群">ブロック</param>
        /// <param name="p_使う番号群">足すブロックの番号 (道が 2 本のもの)</param>
        /// <param name="p_unitig群">配列</param>
        private static void V_全体の窓を足す(Dictionary<ulong, List<窓>> p_表, List<ブロック> p_ブロック群, List<int> p_使う番号群, List<string> p_unitig群)
        {
            Dictionary<ulong, List<窓>> l_足す = new(KmerComparer.S_共通);
            foreach (var l_番 in p_使う番号群)
            {
                List<string>[] l_窓群 = [.. new[] { p_ブロック群[l_番].A_本体, p_ブロック群[l_番].A_少数側群[0].A_配列, }.Select(static x => Enumerable.Range(0, Math.Max(0, x.Length - BubblePhaser.C_窓の長さ + 1)).Select(y => x.Substring(y, BubblePhaser.C_窓の長さ)).ToList())];
                for (var l_道 = 0; l_道 < l_窓群.Length; l_道++)
                {
                    HashSet<string> l_もう一方 = [.. l_窓群[1 - l_道].SelectMany(static x => new[] { x, Util.V_逆相補(x), })];
                    foreach (var l_配列 in l_窓群[l_道].Where(x => !l_もう一方.Contains(x)).Distinct(StringComparer.Ordinal))
                    {
                        V_窓を足す(l_足す, new 窓(l_番, 窓の側.全体, l_道, l_配列, true));
                    }
                }
            }

            var l_使わない = p_unitig群.SelectMany(x => Get_当たり(l_足す, x)).GroupBy(static x => (x.A_窓.A_ブロック, UnitigBuilder.Get_正規向き(x.A_窓.A_配列))).Where(static x => x.Count() > 1).Select(static x => x.Key).ToHashSet();
            foreach (var l_窓 in l_足す.Values.SelectMany(static x => x).Where(x => x.A_Is順 && !l_使わない.Contains((x.A_ブロック, UnitigBuilder.Get_正規向き(x.A_配列)))))
            {
                V_窓を足す(p_表, l_窓);
            }
        }

        /// <summary>
        /// 窓を、両方の向きで表に足す
        /// </summary>
        /// <param name="p_表">窓の表 (ここが変わる)</param>
        /// <param name="p_窓">配列の向きの窓</param>
        private static void V_窓を足す(Dictionary<ulong, List<窓>> p_表, 窓 p_窓)
        {
            foreach (var l_窓 in new[] { p_窓, p_窓 with { A_配列 = Util.V_逆相補(p_窓.A_配列), A_Is順 = false }, })
            {
                if (l_窓.A_配列.Length < BubblePhaser.C_窓の長さ || ReadStartCounter.Get_詰めた値(l_窓.A_配列, 0, BubblePhaser.C_窓の長さ) is not { } l_値)
                {
                    continue;
                }

                if (!p_表.TryGetValue(l_値, out var l_一覧))
                {
                    l_一覧 = [];
                    p_表[l_値] = l_一覧;
                }

                l_一覧.Add(l_窓);
            }
        }

        /// <summary>
        /// 配列の中で、窓が丸ごと合う所を集める
        /// </summary>
        /// <param name="p_表">窓の表</param>
        /// <param name="p_配列">リードか、組んだ配列</param>
        /// <returns>合った窓と、その始まりの位置</returns>
        private static IEnumerable<(窓 A_窓, int A_位置)> Get_当たり(Dictionary<ulong, List<窓>> p_表, string p_配列)
        {
            var l_覆い = ulong.MaxValue >> ((sizeof(ulong) * 8) - (2 * BubblePhaser.C_窓の長さ));
            var l_値 = 0UL;
            var l_続いた数 = 0;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_ID = Util.Get_塩基ID(p_配列[l_位置]);
                if (l_ID is < Consts.塩基ID.A or > Consts.塩基ID.T)
                {
                    l_続いた数 = 0;
                    continue;
                }

                l_値 = ((l_値 << 2) | (uint)(l_ID - 1)) & l_覆い;
                l_続いた数++;
                if (l_続いた数 < BubblePhaser.C_窓の長さ || !p_表.TryGetValue(l_値, out var l_窓群))
                {
                    continue;
                }

                var l_開始 = l_位置 - BubblePhaser.C_窓の長さ + 1;
                foreach (var l_窓 in l_窓群)
                {
                    if (l_開始 + l_窓.A_配列.Length <= p_配列.Length && string.CompareOrdinal(p_配列, l_開始, l_窓.A_配列, 0, l_窓.A_配列.Length) == 0)
                    {
                        yield return (l_窓, l_開始);
                    }
                }
            }
        }

        /// <summary>
        /// 元のリードを 1 回読み、組ごとに、両方のブロックを読む断片を道の組み合わせで数える
        /// </summary>
        /// <param name="p_表">窓の表</param>
        /// <param name="p_組群">組 (前のブロックの番号。次のブロックはその次の番号)</param>
        /// <param name="p_弱い組群">ブロックの中のどの違いを読む断片も数える組</param>
        /// <param name="p_ライブラリ群">ライブラリ</param>
        /// <param name="p_スレッド数">スレッド数</param>
        /// <returns>前のブロックの番号 → 端の違いで数えたものと、どの違いでも数えたもの</returns>
        private static (Dictionary<int, 道の組の数え> A_端, Dictionary<int, 道の組の数え> A_全体) Get_数え(Dictionary<ulong, List<窓>> p_表, List<int> p_組群, List<int> p_弱い組群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, int p_スレッド数)
        {
            var l_数え = p_組群.ToDictionary(static x => x, static _ => new 道の組の数え());
            var l_弱い数え = p_弱い組群.ToDictionary(static x => x, static _ => new 道の組の数え());
            foreach (var l_束 in FastqReader.Get_全ペア塩基列(p_ライブラリ群).Chunk(C_まとめる数))
            {
                var l_当たり群 = new List<(窓 A_窓, int A_位置, bool A_Is順)>?[l_束.Length];
                _ = Parallel.For(0, l_束.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) }, x =>
                {
                    List<(窓 A_窓, int A_位置, bool A_Is順)> l_当たり = [.. Get_当たり(p_表, l_束[x].A_順リード).Select(static y => (y.A_窓, y.A_位置, y.A_窓.A_Is順)), .. Get_当たり(p_表, l_束[x].A_逆リード).Select(static y => (y.A_窓, y.A_位置 + C_リード2の位置, !y.A_窓.A_Is順))];
                    l_当たり群[x] = l_当たり.Count > 1 ? l_当たり : null;
                });
                foreach (var l_当たり in l_当たり群.OfType<List<(窓 A_窓, int A_位置, bool A_Is順)>>())
                {
                    foreach (var l_番 in l_当たり.Select(static x => x.A_窓.A_ブロック).Distinct())
                    {
                        // 同じ側で 2 本以上の道に当たった断片は、どの道か決まらないので数えない
                        if (l_数え.TryGetValue(l_番, out var l_組) && Get_道(l_当たり, l_番, 窓の側.右) is { } l_前 && Get_道(l_当たり, l_番 + 1, 窓の側.左) is { } l_次)
                        {
                            l_組.V_足す(l_前.A_道, l_次.A_道, l_前.A_位置, l_前.A_Is順);
                        }

                        if (l_弱い数え.TryGetValue(l_番, out var l_弱い組) && Get_道(l_当たり, l_番, 窓の側.全体) is { } l_弱い前 && Get_道(l_当たり, l_番 + 1, 窓の側.全体) is { } l_弱い次)
                        {
                            l_弱い組.V_足す(l_弱い前.A_道, l_弱い次.A_道, l_弱い前.A_位置, l_弱い前.A_Is順);
                        }
                    }
                }
            }

            return (l_数え, l_弱い数え);

            static (int A_道, int A_位置, bool A_Is順)? Get_道(List<(窓 A_窓, int A_位置, bool A_Is順)> p_当たり, int p_番, 窓の側 p_側)
            {
                (int A_道, int A_位置, bool A_Is順)? l_結果 = null;
                foreach (var (l_窓, l_位置, l_Is順) in p_当たり)
                {
                    if (l_窓.A_ブロック != p_番 || l_窓.A_側 != p_側)
                    {
                        continue;
                    }

                    if (l_結果 is { } l_前 && l_前.A_道 != l_窓.A_道)
                    {
                        return null;
                    }

                    l_結果 ??= (l_窓.A_道, l_位置, l_Is順);
                }

                return l_結果;
            }
        }

        /// <summary>
        /// 入れ替えるブロックの本体と少数側を入れ替え、配列・泡の記録・所の一覧を書き換える
        /// </summary>
        /// <param name="p_unitig群">配列 (ここが変わる)</param>
        /// <param name="p_変異群">泡の記録</param>
        /// <param name="p_ブロック群">ブロック</param>
        /// <param name="p_入れ替え">入れ替えるブロックの番号 → 本体にする少数側の番号</param>
        /// <param name="p_まとめ">そろえた鎖に入るブロックの番号 → 組になる少数側の番号、鎖の相のブロックの番号、通した株と残した株の断片の合計</param>
        /// <param name="p_所の一覧群">所の一覧 (ここが変わる)</param>
        /// <returns>泡の記録</returns>
        private static List<変異の泡> Get_書き換えた変異(List<string> p_unitig群, List<変異の泡> p_変異群, List<ブロック> p_ブロック群, Dictionary<int, int> p_入れ替え, Dictionary<int, (int A_少数側, int A_番号, double A_通す数, double A_残す数)> p_まとめ, List<string>[] p_所の一覧群)
        {
            List<string> l_前の配列群 = [.. p_unitig群];
            Dictionary<int, List<入れ替え>> l_入れ替え群 = [];
            foreach (var l_組 in p_入れ替え.OrderBy(static x => x.Key).GroupBy(x => p_ブロック群[x.Key].A_配列))
            {
                List<入れ替え> l_一覧 = [];
                foreach (var (l_番, l_少数側) in l_組)
                {
                    var l_ブロック = p_ブロック群[l_番];
                    var l_道 = l_ブロック.A_少数側群[l_少数側].A_配列;
                    var (l_頭, l_尾) = Get_同じ端(l_ブロック.A_本体, l_道);
                    l_一覧.Add(new 入れ替え(l_ブロック.A_位置 + l_頭, l_ブロック.A_位置 + l_ブロック.A_本体.Length - l_尾, l_道[l_頭..^l_尾]));
                }

                l_入れ替え群[l_組.Key] = l_一覧;
                var l_後 = new StringBuilder();
                var l_次 = 0;
                foreach (var l_所 in l_一覧)
                {
                    _ = l_後.Append(l_前の配列群[l_組.Key], l_次, l_所.A_始まり - l_次).Append(l_所.A_配列);
                    l_次 = l_所.A_終わり;
                }

                p_unitig群[l_組.Key] = l_後.Append(l_前の配列群[l_組.Key], l_次, l_前の配列群[l_組.Key].Length - l_次).ToString();
            }

            List<変異の泡> l_結果 = [.. p_変異群];
            foreach (var (l_番, l_まとめ) in p_まとめ)
            {
                var l_少数側 = p_ブロック群[l_番].A_少数側群[l_まとめ.A_少数側];
                l_結果[l_少数側.A_記録の番号] = l_結果[l_少数側.A_記録の番号] with
                {
                    A_多数側の深さ = l_まとめ.A_通す数,
                    A_少数側の深さ = l_まとめ.A_残す数,
                    A_相のブロック = l_まとめ.A_番号,
                    A_Is同点 = Math.Min(l_まとめ.A_通す数, l_まとめ.A_残す数) >= BubblePhaser.C_同点の割合 * (l_まとめ.A_通す数 + l_まとめ.A_残す数)
                };
            }

            // 入れ替えたブロックでは、今までの本体の道を少数側にする。もとの少数側の道が新しい本体に丸ごと無ければ (すぐ隣も入れ替えたとき)、それも残す
            HashSet<int> l_入れ替えた記録 = [];
            List<変異の泡> l_足す = [];
            foreach (var (l_番, l_少数側の番号) in p_入れ替え.OrderBy(static x => x.Key))
            {
                var l_ブロック = p_ブロック群[l_番];
                var l_少数側 = l_ブロック.A_少数側群[l_少数側の番号];
                var l_本体 = Get_写した所(l_ブロック.A_配列, l_ブロック.A_位置, l_ブロック.A_位置 + l_ブロック.A_本体.Length);
                _ = l_入れ替えた記録.Add(l_少数側.A_記録の番号);
                l_結果[l_少数側.A_記録の番号] = l_結果[l_少数側.A_記録の番号] with { A_多数側の道 = l_本体, A_少数側の道 = l_ブロック.A_本体 };
                if (!p_unitig群[l_ブロック.A_配列].Contains(l_少数側.A_配列, StringComparison.Ordinal))
                {
                    l_足す.Add(l_結果[l_少数側.A_記録の番号] with { A_少数側の道 = l_少数側.A_配列 });
                }
            }

            for (var l_番 = 0; l_番 < l_結果.Count; l_番++)
            {
                if (l_結果[l_番].A_Is通した && !l_入れ替えた記録.Contains(l_番))
                {
                    l_結果[l_番] = l_結果[l_番] with { A_多数側の道 = Get_今の所(l_結果[l_番].A_多数側の道) };
                }
            }

            foreach (var l_一覧 in p_所の一覧群)
            {
                for (var l_番 = 0; l_番 < l_一覧.Count; l_番++)
                {
                    l_一覧[l_番] = Get_今の所(l_一覧[l_番]);
                }
            }

            // 新しい本体と同じになった少数側は、本体にあるので除く
            return [.. l_結果.Concat(l_足す).Where(static x => !x.A_Is通した || !string.Equals(x.A_多数側の道, x.A_少数側の道, StringComparison.Ordinal))];

            // 前の配列の中の所を、新しい配列の同じ所に写す (入れ替えた所を含まなければ、そのまま)
            string Get_今の所(string p_道)
            {
                foreach (var l_配列 in l_入れ替え群.Keys)
                {
                    if (Get_場所([l_前の配列群[l_配列]], p_道) is not { } l_場所)
                    {
                        continue;
                    }

                    var l_終わり = l_場所.A_位置 + p_道.Length;
                    if (!l_入れ替え群[l_配列].Any(x => x.A_始まり < l_終わり && x.A_終わり >= l_場所.A_位置))
                    {
                        return p_道;
                    }

                    var l_所 = Get_写した所(l_配列, l_場所.A_位置, l_終わり);
                    return l_場所.A_Is逆 ? Util.V_逆相補(l_所) : l_所;
                }

                return p_道;
            }

            string Get_写した所(int p_配列, int p_始まり, int p_終わり)
            {
                var (l_始まり, l_終わり) = (Get_写した位置(p_配列, p_始まり), Get_写した位置(p_配列, p_終わり));
                return p_unitig群[p_配列][l_始まり..l_終わり];
            }

            int Get_写した位置(int p_配列, int p_位置)
            {
                var l_ずれ = 0;
                foreach (var l_所 in l_入れ替え群[p_配列])
                {
                    if (p_位置 >= l_所.A_終わり)
                    {
                        l_ずれ += l_所.A_配列.Length - (l_所.A_終わり - l_所.A_始まり);
                    }
                    else if (p_位置 > l_所.A_始まり)
                    {
                        return l_所.A_始まり + l_ずれ + Math.Min(p_位置 - l_所.A_始まり, l_所.A_配列.Length);
                    }
                }

                return p_位置 + l_ずれ;
            }
        }

        #endregion

        #region 内部の型

        /// <summary>
        /// 窓が見分ける、ブロックの違う所の側
        /// </summary>
        private enum 窓の側
        {
            /// <summary>
            /// 違う所の始まり
            /// </summary>
            左,

            /// <summary>
            /// 違う所の終わり
            /// </summary>
            右,

            /// <summary>
            /// 違う所のどこか
            /// </summary>
            全体,
        }

        /// <summary>
        /// 隣り合う 2 つのブロックの、道の組み合わせごとの断片の数え
        /// </summary>
        internal sealed class 道の組の数え
        {
            /// <summary>
            /// (前のブロックの道, 次のブロックの道) → 断片の数 (道 0 が本体、1 からが少数側)
            /// </summary>
            public Dictionary<(int A_前, int A_次), int> A_数 { get; } = [];

            /// <summary>
            /// 断片の位置の種類
            /// </summary>
            public HashSet<int> A_位置 { get; } = [];

            /// <summary>
            /// 順向きの断片の数
            /// </summary>
            public int A_順の数 { get; private set; }

            /// <summary>
            /// 逆向きの断片の数
            /// </summary>
            public int A_逆の数 { get; private set; }

            /// <summary>
            /// 断片を 1 つ数える
            /// </summary>
            /// <param name="p_前">前のブロックの道</param>
            /// <param name="p_次">次のブロックの道</param>
            /// <param name="p_位置">断片の位置</param>
            /// <param name="p_Is順">順向きか</param>
            public void V_足す(int p_前, int p_次, int p_位置, bool p_Is順)
            {
                this.A_数[(p_前, p_次)] = this.A_数.GetValueOrDefault((p_前, p_次)) + 1;
                _ = this.A_位置.Add((p_位置 * 2) + (p_Is順 ? 1 : 0));
                if (p_Is順)
                {
                    this.A_順の数++;
                }
                else
                {
                    this.A_逆の数++;
                }
            }
        }

        /// <summary>
        /// ブロックの少数側の道
        /// </summary>
        /// <param name="A_記録の番号">泡の記録の並びの中の番号</param>
        /// <param name="A_配列">道 (配列の向き)</param>
        /// <param name="A_数">断片の数</param>
        private sealed record 少数側の道(int A_記録の番号, string A_配列, double A_数);

        /// <summary>
        /// 配列の上に置いた相のブロック
        /// </summary>
        /// <param name="A_配列">配列の番号</param>
        /// <param name="A_位置">本体の道の始まりの位置</param>
        /// <param name="A_番号">相のブロックの番号</param>
        /// <param name="A_本体">本体の道 (配列の向き)</param>
        /// <param name="A_頭">すべての道で同じ頭の長さ</param>
        /// <param name="A_尾">すべての道で同じ尾の長さ</param>
        /// <param name="A_本体の数">本体の道の断片の数</param>
        /// <param name="A_少数側群">少数側の道</param>
        private sealed record ブロック(int A_配列, int A_位置, int A_番号, string A_本体, int A_頭, int A_尾, double A_本体の数, List<少数側の道> A_少数側群)
        {
            /// <summary>
            /// 違う所の始まり (配列の中の位置)
            /// </summary>
            public int A_始まり => this.A_位置 + this.A_頭;

            /// <summary>
            /// 違う所の終わり (配列の中の位置、その次)
            /// </summary>
            public int A_終わり => this.A_位置 + this.A_本体.Length - this.A_尾;

            /// <summary>
            /// 道が 2 本で、どちらの株が多いかを決められないか
            /// </summary>
            public bool A_Is同点 => this.A_少数側群.Count == 1 && this.A_少数側群[0].A_数 >= BubblePhaser.C_同点の割合 * (this.A_本体の数 + this.A_少数側群[0].A_数);
        }

        /// <summary>
        /// 同じ株の道をたどる鎖の中の、ブロック 1 つ
        /// </summary>
        /// <param name="A_ブロック">ブロックの番号</param>
        /// <param name="A_少数側">本体と組になる少数側の番号 (0 から)</param>
        /// <param name="A_Is別の株">本体が、鎖の最初のブロックの本体と別の株か</param>
        /// <param name="A_Is弱い">前のブロックと、少ない断片だけで繋がっているか</param>
        private sealed record 鎖の要素(int A_ブロック, int A_少数側, bool A_Is別の株, bool A_Is弱い);

        /// <summary>
        /// 道を見分ける窓
        /// </summary>
        /// <param name="A_ブロック">ブロックの番号</param>
        /// <param name="A_側">違う所の側</param>
        /// <param name="A_道">道 (0 が本体、1 からが少数側)</param>
        /// <param name="A_配列">窓の配列</param>
        /// <param name="A_Is順">配列の向きか (偽なら逆相補)</param>
        private sealed record 窓(int A_ブロック, 窓の側 A_側, int A_道, string A_配列, bool A_Is順);

        /// <summary>
        /// 前の配列の [始まり, 終わり) を、別の道の配列に置き換えること
        /// </summary>
        /// <param name="A_始まり">始まり</param>
        /// <param name="A_終わり">終わり (その次)</param>
        /// <param name="A_配列">置き換える配列</param>
        private sealed record 入れ替え(int A_始まり, int A_終わり, string A_配列);

        #endregion
    }
}
