using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 折り返して 2 重に書かれた配列を半分にする処理の検証
    /// </summary>
    public class PalindromeCutterTests
    {
        #region 公開メソッド

        /// <summary>
        /// 500 塩基以上の折り返しは前の半分になり、短い回文と、1 塩基でも違うものは変わらない
        /// </summary>
        /// <param name="p_腕の長さ">片側の長さ</param>
        /// <param name="p_Is違いあり">後ろの半分に違いを 1 つ入れるか</param>
        /// <param name="p_Is半分">半分になるはずか</param>
        [Theory]
        [InlineData(250, false, true)]
        [InlineData(249, false, false)]
        [InlineData(250, true, false)]
        public void V_全長が自分の逆相補と同じ配列だけを半分にする(int p_腕の長さ, bool p_Is違いあり, bool p_Is半分)
        {
            var l_腕 = Get_乱数配列(p_腕の長さ, 1);
            var l_全体 = l_腕 + Util.V_逆相補(l_腕);
            if (p_Is違いあり)
            {
                l_全体 = (l_全体[0] == 'A' ? 'C' : 'A') + l_全体[1..];
            }

            var l_ほか = Get_乱数配列(600, 2);
            var l_結果 = PalindromeCutter.Get_半分にした配列群([l_ほか, l_全体], out var l_長さ群);
            Assert.Equal([l_ほか, p_Is半分 ? l_腕 : l_全体], l_結果);
            Assert.Equal(p_Is半分 ? [l_全体.Length] : [], l_長さ群);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数の配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)])]);
        }

        #endregion
    }
}
