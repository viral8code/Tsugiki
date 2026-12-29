using Tsugiki.Commons;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 間の塩基が決まらずに繋げなかった端どうしのうち、リード対で隣と決まるものに印を付ける (配列は変えない)
    /// </summary>
    /// <remarks>
    /// 相手の決め方と、潰れた反復を挟んでゲノムの後ろと前を続けない決まりは、PairLinkJoiner で繋ぐときと同じ。
    /// タイル状のアンプリコンでは、断片がプライマーの位置から始まり、深さも産物ごとに違うので、組の位置の種類と深さは見ない。
    /// </remarks>
    internal static class NeighborMarker
    {
        #region 公開メソッド

        /// <summary>
        /// 隣と決まる端に、相手の番号と向きの印を付ける
        /// </summary>
        /// <param name="p_配列群">形を決めた配列群 (少数側を足す前)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_頭の対群">リード対の、それぞれの頭の目印を詰めた値</param>
        /// <param name="p_深さを測る">配列ごとの、k-mer の深さの中央値を測る手段</param>
        /// <param name="p_Isアンプリコン">タイル状のアンプリコンのデータか</param>
        /// <returns>印を付けた配列群 (並びは元のまま)</returns>
        public static List<形を決めた配列> Get_印を付けた配列群(List<形を決めた配列> p_配列群, int p_k長, List<(ulong A_順, ulong A_逆)> p_頭の対群, Func<IReadOnlyList<string>, IReadOnlyList<double>> p_深さを測る, bool p_Isアンプリコン = false)
        {
            // 環と、両端まで決まった線状の配列には、続きがない
            var l_番号群 = Enumerable.Range(0, p_配列群.Count).Where(x => p_配列群[x].A_形 is 配列の形.断片 && p_配列群[x].A_配列.Length >= SpanningReadJoiner.C_長さの倍数 * p_k長).ToList();
            if (l_番号群.Count < 2)
            {
                return p_配列群;
            }

            List<string> l_長い群 = [.. l_番号群.Select(x => p_配列群[x].A_配列)];
            var (l_候補群, _, _) = PairLinkJoiner.Get_候補群(l_長い群, PairLinkJoiner.Get_目印(l_長い群, [.. p_配列群.Select(static x => x.A_配列)]), p_頭の対群, p_Isアンプリコン ? 1 : PairLinkJoiner.C_位置の種類の下限);
            if (l_候補群.Count == 0)
            {
                return p_配列群;
            }

            var l_測る番号群 = l_候補群.SelectMany(static x => new[] { x.A_端1 >> 1, x.A_端2 >> 1, }).Distinct().Order().ToList();
            var l_深さ = l_測る番号群.Zip(p_深さを測る([.. l_測る番号群.Select(x => PairLinkJoiner.Get_真ん中(l_長い群[x], PairLinkJoiner.C_深さの窓の長さ))])).ToDictionary(static x => x.First, static x => x.Second);
            var l_決まった群 = PairLinkJoiner.Get_繋ぎ(l_候補群, p_Isアンプリコン ? l_深さ.ToDictionary(static x => x.Key, static _ => 1D) : l_深さ);
            Logger.V_出力_そのまま($"[Debug] リード対で結ばれる端 (配列と端:配列と端:組の数:採否): {string.Join(' ', l_候補群.Select(x => FormattableString.Invariant($"{Get_端の名(x.A_端1)}:{Get_端の名(x.A_端2)}:{x.A_組数}:{(l_決まった群.ContainsValue(x) ? "採る" : "外す")}")))}");
            List<形を決めた配列> l_結果 = [.. p_配列群];
            foreach (var (l_端, l_繋ぎ) in l_決まった群)
            {
                var l_相手の端 = l_繋ぎ.A_端1 == l_端 ? l_繋ぎ.A_端2 : l_繋ぎ.A_端1;
                // 末尾の先に相手の頭が来るか、頭の手前に相手の末尾が来るなら、相手は順の向き
                var l_印 = new 隣の印(l_番号群[l_相手の端 >> 1] + 1, (l_端 & 1) == (l_相手の端 & 1), l_繋ぎ.A_組数);
                var l_番号 = l_番号群[l_端 >> 1];
                l_結果[l_番号] = (l_端 & 1) == 0 ? l_結果[l_番号] with { A_次の隣 = l_印 } : l_結果[l_番号] with { A_前の隣 = l_印 };
            }

            return l_結果;

            string Get_端の名(int p_端)
            {
                return FormattableString.Invariant($"{l_番号群[p_端 >> 1] + 1}{((p_端 & 1) == 0 ? "末尾" : "頭")}({l_深さ[p_端 >> 1]:F0})");
            }
        }

        #endregion
    }
}
