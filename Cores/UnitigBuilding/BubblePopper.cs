using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 読み誤りとみられる単純な泡 (同じ所で分かれて同じ所で合流する 2 本の短い道) の浅い側を消す
    /// </summary>
    /// <remarks>
    /// 長いホモポリマー (G や C の連続) では、リードの読み誤りで連続の長さが 1 つずれ、本道の横に 1 塩基だけ短い (長い) 道ができる。
    /// 泡が残ると、本道が泡の両端で切れる。次をすべて満たす泡だけを潰す。
    /// - 入口は入 1・出 2、出口は入 2・出 1 で、2 本の道はどちらも 1 本の unitig、長さは 2k+1 塩基以下
    /// - 違いがホモポリマー (C_ホモポリマーの最短 塩基以上) の長さの 1 塩基のずれだけで、浅い側が深い側の C_ホモポリマーの深さの比 倍以下
    ///   (C_長いホモポリマーの最短 塩基以上の連続では C_長いホモポリマーの深さの比 倍以下)
    /// - または違いが 1 塩基の置換だけで、浅い側が深い側の C_置換の深さの比 倍以下
    /// - どちらの違いでも、浅い側が片方の鎖のリードにほとんど出ず (決まった場所の読み誤り)、深い側より浅い
    /// 深さは間引く前の元のリードで測る (呼び出し側が渡す)。
    /// それ以外の泡 (準種や近縁株の違いかもしれないもの) は潰さずに残し、そこで切れたままにする。
    /// 浅い道の k-mer を消すだけで辺は足さないので、別々の場所を繋ぐ誤結合は生まれない。
    /// </remarks>
    internal static class BubblePopper
    {
        #region 定数

        /// <summary>
        /// 長さのずれを読み誤りとみなすホモポリマーの最短の長さ (長い側で数える)
        /// </summary>
        public const int C_ホモポリマーの最短 = 6;

        /// <summary>
        /// ホモポリマーの長さ違いの泡で、浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_ホモポリマーの深さの比 = 0.5D;

        /// <summary>
        /// 長さのずれの読み誤りが特に多い、長いホモポリマーの最短の長さ (長い側で数える)
        /// </summary>
        /// <remarks>
        /// slur09 の C の 11 連続では、元のリードの 3 割ほどが 10 か 12 に読まれていた (両鎖に出る)。
        /// </remarks>
        public const int C_長いホモポリマーの最短 = 10;

        /// <summary>
        /// 長いホモポリマーの長さ違いの泡で、浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_長いホモポリマーの深さの比 = 0.8D;

        /// <summary>
        /// 1 塩基の置換の泡で、浅い側の深さの上限 (深い側に対する比)
        /// </summary>
        public const double C_置換の深さの比 = 0.2D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 形と違いの種類が合う泡の候補を集める (索引は変えない、深さはまだ見ない)
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_索引">信頼できる k-mer 集合</param>
        /// <returns>泡の 2 本の道と違いの種類</returns>
        public static List<(string A_道1, string A_道2, 泡の種類 A_種類)> Get_泡の候補(IReadOnlyList<string> p_unitig群, TrustedKmerIndex p_索引)
        {
            var l_k長 = p_索引.A_k長;
            var l_始まり = TipClipper.Get_始まりの表(p_unitig群, l_k長);
            Dictionary<string, (string A_道1, string A_道2, 泡の種類 A_種類)> l_泡群 = new(StringComparer.Ordinal);
            foreach (var l_unitig in p_unitig群)
            {
                if (l_unitig.Length > (2 * l_k長) + 1)
                {
                    continue;
                }

                foreach (var l_道1 in new[] { l_unitig, Util.V_逆相補(l_unitig), })
                {
                    if (Get_泡(l_始まり, l_道1, l_k長) is { } l_泡)
                    {
                        // 同じ泡は両方の道から、両方の向きで見つかるので、2 本の正規向きの組で 1 つにまとめる
                        var l_鍵 = string.Join('|', new[] { UnitigBuilder.Get_正規向き(l_泡.A_道1), UnitigBuilder.Get_正規向き(l_泡.A_道2), }.Order(StringComparer.Ordinal));
                        l_泡群.TryAdd(l_鍵, l_泡);
                        break;
                    }
                }
            }

            return [.. l_泡群.OrderBy(x => x.Key, StringComparer.Ordinal).Select(x => x.Value)];
        }

        /// <summary>
        /// 泡の 2 本の道の深さから、潰すかを決める
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <param name="p_種類">違いの種類</param>
        /// <param name="p_深さ1">道の深さ</param>
        /// <param name="p_深さ2">もう 1 本の道の深さ</param>
        /// <returns>潰すなら、その記録 (浅い側を消す)、潰さないなら null</returns>
        public static 潰した泡? Get_潰す泡(string p_道1, string p_道2, 泡の種類 p_種類, 鎖ごとの深さ p_深さ1, 鎖ごとの深さ p_深さ2)
        {
            if (p_深さ1.A_合計 == p_深さ2.A_合計)
            {
                return null;
            }

            var (l_深い, l_浅い, l_深い深さ, l_浅い深さ) = p_深さ1.A_合計 > p_深さ2.A_合計 ? (p_道1, p_道2, p_深さ1, p_深さ2) : (p_道2, p_道1, p_深さ2, p_深さ1);
            var l_比 = p_種類 != 泡の種類.ホモポリマー ? C_置換の深さの比 : Get_ホモポリマーの長さ(l_深い, l_浅い) >= C_長いホモポリマーの最短 ? C_長いホモポリマーの深さの比 : C_ホモポリマーの深さの比;
            var l_Is潰す = l_浅い深さ.A_合計 <= l_比 * l_深い深さ.A_合計 || l_浅い深さ.Is片鎖に偏る(l_深い深さ);
            return l_Is潰す ? new 潰した泡(l_深い, l_浅い, p_種類, l_深い深さ.A_合計, l_浅い深さ.A_合計) : null;
        }

        /// <summary>
        /// 2 本の道の違いが、ホモポリマーの長さの 1 塩基のずれだけか
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>長い側の連続の長さが C_ホモポリマーの最短 以上で、1 塩基の挿入か欠失だけで一致するなら真</returns>
        public static bool Isホモポリマーのずれ(string p_道1, string p_道2)
        {
            return Get_ホモポリマーの長さ(p_道1, p_道2) >= C_ホモポリマーの最短;
        }

        /// <summary>
        /// 2 本の道が 1 塩基の挿入か欠失だけで一致するとき、その塩基を含む長い側の連続の長さ
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>連続の長さ (1 塩基の挿入か欠失で一致しなければ 0)</returns>
        public static int Get_ホモポリマーの長さ(string p_道1, string p_道2)
        {
            var (l_長い, l_短い) = p_道1.Length >= p_道2.Length ? (p_道1, p_道2) : (p_道2, p_道1);
            if (l_長い.Length != l_短い.Length + 1)
            {
                return 0;
            }

            var l_位置 = 0;
            while (l_位置 < l_短い.Length && l_長い[l_位置] == l_短い[l_位置])
            {
                l_位置++;
            }

            if (!string.Equals(l_長い[(l_位置 + 1)..], l_短い[l_位置..], StringComparison.Ordinal))
            {
                return 0;
            }

            // 最初に食い違った位置の塩基を含む、長い側の連続の長さ (左へずらして消しても同じ配列になるので、左にも数える)
            var l_塩基 = l_長い[l_位置];
            var l_左 = l_位置;
            while (l_左 > 0 && l_長い[l_左 - 1] == l_塩基)
            {
                l_左--;
            }

            var l_右 = l_位置;
            while (l_右 + 1 < l_長い.Length && l_長い[l_右 + 1] == l_塩基)
            {
                l_右++;
            }

            return l_右 - l_左 + 1;
        }

        /// <summary>
        /// 同じ長さの 2 本の道の、食い違う塩基の数
        /// </summary>
        /// <param name="p_道1">道</param>
        /// <param name="p_道2">もう 1 本の道</param>
        /// <returns>食い違いの数 (長さが違えば -1)</returns>
        public static int Get_置換の数(string p_道1, string p_道2)
        {
            if (p_道1.Length != p_道2.Length)
            {
                return -1;
            }

            var l_数 = 0;
            for (var l_位置 = 0; l_位置 < p_道1.Length; l_位置++)
            {
                if (p_道1[l_位置] != p_道2[l_位置])
                {
                    l_数++;
                }
            }

            return l_数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 道の入口から出るもう 1 本の道と、読み誤りの形の単純な泡を作るなら、その泡を返す
        /// </summary>
        /// <param name="p_始まり">始まりの表</param>
        /// <param name="p_道1">入口から出る向きの道</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>泡の 2 本の道と違いの種類、なければ null</returns>
        private static (string A_道1, string A_道2, 泡の種類 A_種類)? Get_泡(Dictionary<string, List<string>> p_始まり, string p_道1, int p_k長)
        {
            var l_入口 = p_道1[..(p_k長 - 1)];
            var l_出口 = p_道1[^(p_k長 - 1)..];
            if (string.Equals(l_入口, l_出口, StringComparison.Ordinal))
            {
                return null;
            }

            // 入口: 出 2 (この 2 本)、入 1
            var l_出る道 = p_始まり.GetValueOrDefault(l_入口, []);
            if (l_出る道.Count != 2 || TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_入口), p_k長).Count != 1)
            {
                return null;
            }

            var l_道2 = string.Equals(l_出る道[0], p_道1, StringComparison.Ordinal) ? l_出る道[1] : l_出る道[0];
            if (l_道2.Length > (2 * p_k長) + 1 || string.Equals(l_道2, Util.V_逆相補(p_道1), StringComparison.Ordinal) || !l_道2.EndsWith(l_出口, StringComparison.Ordinal))
            {
                return null;
            }

            // 出口: 入 2 (この 2 本)、出 1
            if (TipClipper.Get_続き(p_始まり, Util.V_逆相補(l_出口), p_k長).Count != 2 || p_始まり.GetValueOrDefault(l_出口, []).Count != 1)
            {
                return null;
            }

            return Isホモポリマーのずれ(p_道1, l_道2) ? (p_道1, l_道2, 泡の種類.ホモポリマー) : Get_置換の数(p_道1, l_道2) == 1 ? (p_道1, l_道2, 泡の種類.置換) : null;
        }

        #endregion
    }
}
