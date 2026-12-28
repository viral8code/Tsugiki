using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 浅い本物の分節から混入の印を外すテスト
    /// </summary>
    public class SegmentRescuerTests
    {
        #region 公開メソッド

        [Fact]
        public void 八本に足りない分だけ深い順に印を外す()
        {
            // 印のない 6 本に、印の付いた 0.05・0.15・0.1 の 3 本
            List<形を決めた配列> l_配列群 = [.. Enumerable.Range(0, 6).Select(static x => Get_分節(x, 1D, false)), Get_分節(6, 0.05D, true), Get_分節(7, 0.15D, true), Get_分節(8, 0.1D, true)];

            var l_結果 = SegmentRescuer.Get_印を外した配列群(l_配列群);

            Assert.Equal([true, false, false], l_結果.Skip(6).Select(static x => x.A_混入!.A_Is混入の疑い));
            Assert.Equal([false, true, true], l_結果.Skip(6).Select(static x => x.A_混入!.A_Is本体グループ));
            Assert.Equal(l_配列群.Select(static x => x.A_配列), l_結果.Select(static x => x.A_配列));
        }

        [Fact]
        public void 八本そろっていれば外さない()
        {
            List<形を決めた配列> l_配列群 = [.. Enumerable.Range(0, 8).Select(static x => Get_分節(x, 1D, false)), Get_分節(8, 0.15D, true)];

            Assert.True(SegmentRescuer.Get_印を外した配列群(l_配列群)[8].A_混入!.A_Is混入の疑い);
        }

        [Fact]
        public void 深い分節に似たものと浅すぎるものと端のそろわないものは外さない()
        {
            var l_本物 = Get_分節(0, 1D, false);
            var l_似た = l_本物 with { A_混入 = new 混入の判定(2, 0.1D, true) };
            var l_浅い = Get_分節(1, 0.01D, true);
            var l_端なし = Get_分節(2, 0.1D, true);
            l_端なし = l_端なし with { A_配列 = l_端なし.A_配列[100..] };

            var l_結果 = SegmentRescuer.Get_印を外した配列群([l_本物, l_似た, l_浅い, l_端なし]);

            Assert.All(l_結果.Skip(1), static x => Assert.True(x.A_混入!.A_Is混入の疑い));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 両端に共通の配列を持つ、互いに似ていない分節 (奇数の種は逆向き)
        /// </summary>
        private static 形を決めた配列 Get_分節(int p_種, double p_深さ, bool p_Is疑い)
        {
            var l_乱数 = new Random(p_種 + 100);
            var l_配列 = "AGCAAAAGCAGG" + string.Concat(Enumerable.Range(0, 1200).Select(_ => "ACGT"[l_乱数.Next(4)])) + "CCTTGTTTCTACT";
            if (p_種 % 2 == 1)
            {
                l_配列 = LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(l_配列)));
            }

            return new 形を決めた配列(l_配列, 配列の形.線状) { A_混入 = new 混入の判定(p_種 + 1, p_深さ, p_Is疑い, !p_Is疑い) };
        }

        #endregion
    }
}
