using Tsugiki.Commons;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 1 種類の塩基だけでできた、どこにも繋がらない配列を見分ける
    /// </summary>
    /// <remarks>
    /// 読めなかったリード (全体が G) や、poly(A) だけのリードがあると、同じ塩基だけの k-mer が 1 つの配列になって残る。どこから来たかを示す情報はない。
    /// ほかの配列の端と k-1 塩基で重なるものは、ゲノムの本物の連続のことがあるので残す。
    /// </remarks>
    internal static class HomopolymerFilter
    {
        #region 公開メソッド

        /// <summary>
        /// 書き出す配列の番号を返す (除くと何も残らないときは、すべて残す)
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>残す配列の番号 (元の順)</returns>
        public static List<int> Get_残す番号群(IReadOnlyList<string> p_配列群, int p_k長)
        {
            List<int> l_残す = [.. Enumerable.Range(0, p_配列群.Count).Where(i => !Is1種類(p_配列群[i]) || Is繋がる(i))];
            return l_残す.Count > 0 ? l_残す : [.. Enumerable.Range(0, p_配列群.Count)];

            bool Is繋がる(int p_番号)
            {
                var l_順 = new string(p_配列群[p_番号][0], Math.Min(p_k長 - 1, p_配列群[p_番号].Length));
                var l_逆 = Util.V_逆相補(l_順);
                return Enumerable.Range(0, p_配列群.Count).Any(i => i != p_番号 && !Is1種類(p_配列群[i]) && (Has端(p_配列群[i], l_順) || Has端(p_配列群[i], l_逆)));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 種類の塩基だけでできているか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>できていれば真</returns>
        private static bool Is1種類(string p_配列)
        {
            return p_配列.Length > 0 && !p_配列.AsSpan().ContainsAnyExcept(p_配列[0]);
        }

        /// <summary>
        /// 配列のどちらかの端が、渡した並びか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_並び">塩基の並び</param>
        /// <returns>どちらかの端が一致すれば真</returns>
        private static bool Has端(string p_配列, string p_並び)
        {
            return p_配列.StartsWith(p_並び, StringComparison.Ordinal) || p_配列.EndsWith(p_並び, StringComparison.Ordinal);
        }

        #endregion
    }
}
