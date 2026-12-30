using Tsugiki.Commons;

namespace Tsugiki.Cores.UnitigBuilding
{
    /// <summary>
    /// 折り返して 2 重に書かれた配列を、半分にする
    /// </summary>
    /// <remarks>
    /// ゲノムの端のヘアピンのような回文の真ん中では、次の k-mer が今の k-mer の逆相補になる。グラフの道はそこで来た道を逆向きに戻るので、配列とその逆相補が 1 本に繋がる。
    /// 後ろの半分は前の半分と同じ中身なので、前の半分だけを残す。短いものは、ゲノムの中に実在する回文のことがあるので変えない。
    /// </remarks>
    internal static class PalindromeCutter
    {
        #region 定数

        /// <summary>
        /// 半分にする配列の最短の長さ
        /// </summary>
        public const int C_最短 = 500;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 全長が自分の逆相補と同じ配列を、前の半分に置き換える (並びの順は変えない)
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_半分にした長さ群">半分にした配列の、元の長さ</param>
        /// <returns>置き換えた配列群</returns>
        public static List<string> Get_半分にした配列群(IReadOnlyList<string> p_配列群, out List<int> p_半分にした長さ群)
        {
            p_半分にした長さ群 = [.. p_配列群.Where(Is折り返し).Select(static x => x.Length)];
            return [.. p_配列群.Select(static x => Is折り返し(x) ? x[..(x.Length / 2)] : x)];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 半分にする長さがあり、全長が自分の逆相補と同じか
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>同じなら真</returns>
        private static bool Is折り返し(string p_配列)
        {
            return p_配列.Length >= C_最短 && string.Equals(p_配列, Util.V_逆相補(p_配列), StringComparison.Ordinal);
        }

        #endregion
    }
}
