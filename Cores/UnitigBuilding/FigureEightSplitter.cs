using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 1 つの短い unitig (要) を挟んで 2 つの輪が繋がった 8 の字の形を、要を両方に付けた 2 本の配列に分ける
    /// </summary>
    /// <remarks>
    /// 要 H の後ろに X1 と X2 の 2 本が続き、H の前にも同じ X1 と X2 が来て、X1 と X2 の前後が H だけのとき、
    /// グラフは H-X1-H と H-X2-H の 2 つの輪が H で繋がった 8 の字になる。この形のままだと、どの unitig も H で切れる。
    /// Xi の前後は H しかないので、線状の H+Xi (Xi の後ろの H の始まりまで) は、真のゲノムがどうであれその部分配列になる。
    /// 8 の字を作るゲノムには、次の 3 通りがありうる。
    /// - 別々の分子の 2 つの環が H を共有している (T4 型のファージの実データでは、浅い本体と、深さ 20 倍の約 500 bp の小さな環)
    /// - 1 本の環 X1-H-X2-H に H が 2 か所ある
    /// - H-Xi の繰り返しが何回か並んでいる
    /// どれかは選ばない。H+Xi は環に閉じる形で書き出すが、継ぎ目にもう片方の輪の枝が残るので、環状とは判定されず断片として書き出される。
    /// 要が 2 つの輪のどちらよりも長いときは、1 つの環の一部だけが 2 通りに分かれたもの (長さの違う株の混ざり) とみて分けない。
    /// 分けると、共通の長い部分 (ゲノムのほぼ全部) が 2 回書き出される。
    /// 辺を足さず、各配列は H の前後にしか継ぎ目がないので、別々の場所を繋ぐ誤結合は生まれない。
    /// </remarks>
    internal static class FigureEightSplitter
    {
        #region 公開メソッド

        /// <summary>
        /// 8 の字の形を分けた unitig 群を作る
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>8 の字を分けた unitig 群 (分けたものがなければ入力と同じ並び)</returns>
        public static List<string> Get_8の字を分けたunitig群(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_始まり = Get_始まりの表(p_unitig群, p_k長);
            HashSet<string> l_使った = new(StringComparer.Ordinal);
            List<string> l_足す = [];
            var l_分けた数 = 0;
            foreach (var l_unitig in p_unitig群)
            {
                if (l_使った.Contains(l_unitig))
                {
                    continue;
                }

                foreach (var l_要 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (Get_輪(l_始まり, l_要, p_k長) is not { } l_輪 || l_要.Length > Math.Max(l_輪.A_1.Length, l_輪.A_2.Length))
                    {
                        continue;
                    }

                    foreach (var l_配列 in new[] { l_要, l_輪.A_1, l_輪.A_2, })
                    {
                        _ = l_使った.Add(l_配列);
                        _ = l_使った.Add(Util.V_逆相補(l_配列));
                    }

                    l_足す.Add(UnitigBuilder.Get_正規向き(l_要 + l_輪.A_1[(p_k長 - 1)..]));
                    l_足す.Add(UnitigBuilder.Get_正規向き(l_要 + l_輪.A_2[(p_k長 - 1)..]));
                    Logger.V_出力(メッセージID.八の字を分けた, l_要.Length, l_輪.A_1.Length, l_輪.A_2.Length);
                    l_分けた数++;
                    break;
                }
            }

            if (l_分けた数 == 0)
            {
                return [.. p_unitig群];
            }

            return [.. p_unitig群.Where(x => !l_使った.Contains(x)), .. l_足す];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 向きのついた要 H から出る 2 つの輪を探す
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_要">要の候補 (向きつき)</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>2 本の輪 (向きつき、H の後ろに続く向き)、8 の字でなければ null</returns>
        private static (string A_1, string A_2)? Get_輪(Dictionary<string, List<string>> p_始まり, string p_要, int p_k長)
        {
            var l_逆の要 = Util.V_逆相補(p_要);
            if (string.Equals(p_要, l_逆の要, StringComparison.Ordinal))
            {
                return null;
            }

            var l_後ろ = Get_続き(p_始まり, p_要, p_k長);
            var l_前 = Get_続き(p_始まり, l_逆の要, p_k長).Select(Util.V_逆相補).ToList();
            if (l_後ろ.Count != 2 || l_前.Count != 2 || !l_後ろ.Order(StringComparer.Ordinal).SequenceEqual(l_前.Order(StringComparer.Ordinal), StringComparer.Ordinal))
            {
                return null;
            }

            var (l_1, l_2) = (l_後ろ[0], l_後ろ[1]);
            foreach (var l_輪 in new[] { l_1, l_2, })
            {
                if (string.Equals(l_輪, p_要, StringComparison.Ordinal) || string.Equals(l_輪, l_逆の要, StringComparison.Ordinal))
                {
                    return null;
                }

                var l_輪の後ろ = Get_続き(p_始まり, l_輪, p_k長);
                var l_輪の前 = Get_続き(p_始まり, Util.V_逆相補(l_輪), p_k長);
                if (l_輪の後ろ.Count != 1 || !string.Equals(l_輪の後ろ[0], p_要, StringComparison.Ordinal) || l_輪の前.Count != 1 || !string.Equals(l_輪の前[0], l_逆の要, StringComparison.Ordinal))
                {
                    return null;
                }
            }

            return string.Equals(l_1, Util.V_逆相補(l_2), StringComparison.Ordinal) ? null : (l_1, l_2);
        }

        /// <summary>
        /// 始まりの k-1 塩基から、その塩基で始まる向きの unitig を引く表を作る
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>始まりの k-1 塩基 → その向きの unitig</returns>
        private static Dictionary<string, List<string>> Get_始まりの表(IReadOnlyList<string> p_unitig群, int p_k長)
        {
            var l_表 = new Dictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                foreach (var l_向き in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    var l_鍵 = l_向き[..(p_k長 - 1)];
                    if (!l_表.TryGetValue(l_鍵, out var l_一覧))
                    {
                        l_一覧 = [];
                        l_表[l_鍵] = l_一覧;
                    }

                    if (!l_一覧.Contains(l_向き))
                    {
                        l_一覧.Add(l_向き);
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 向きのついた unitig の末尾から続く unitig
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_配列">向きのついた unitig</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>続く unitig (その向き)</returns>
        private static List<string> Get_続き(Dictionary<string, List<string>> p_始まり, string p_配列, int p_k長)
        {
            return p_始まり.TryGetValue(p_配列[^(p_k長 - 1)..], out var l_一覧) ? l_一覧 : [];
        }

        #endregion
    }
}
