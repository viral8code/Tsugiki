using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Xunit;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 配列に含まれる道をまとめて探す索引の単体テスト
    /// </summary>
    public sealed class PathLocatorTests
    {
        /// <summary>
        /// 1 つずつ文字列を探したときと同じ道と位置を返す (短い道、頭が同じ道、2 回出る道、逆向きだけの道も。配列には N がある)
        /// </summary>
        [Fact]
        public void 一つずつ探した結果と同じ()
        {
            var l_乱数 = new Random(91);
            string Get_乱数配列(int p_長さ) => string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
            var l_くり返し = Get_乱数配列(80);
            var l_配列 = Get_乱数配列(300) + l_くり返し + Get_乱数配列(200) + l_くり返し + "N" + Get_乱数配列(150);
            List<string> l_道群 =
            [
                l_配列[10..90], l_配列[10..60], l_配列[10..41], Util.V_逆相補(l_配列[120..260]), l_くり返し, Util.V_逆相補(l_くり返し),
                l_配列[5..25], "ACG", l_配列[^40..], Get_乱数配列(70), l_配列[^60..] + "A", l_配列[10..60] + "A", l_配列[10..60] + "C",
            ];
            var l_結果 = new PathLocator(l_道群).Get_位置群(l_配列);
            for (var l_番号 = 0; l_番号 < l_道群.Count; l_番号++)
            {
                var l_順 = l_配列.IndexOf(l_道群[l_番号], StringComparison.Ordinal);
                var l_正解 = l_順 >= 0 ? l_順 : l_配列.IndexOf(Util.V_逆相補(l_道群[l_番号]), StringComparison.Ordinal);
                Assert.Equal(l_正解, l_結果.GetValueOrDefault(l_番号, -1));
            }

            Assert.True(new PathLocator([]).A_Is空);
            Assert.Empty(new PathLocator([]).Get_位置群(l_配列));
        }
    }
}
