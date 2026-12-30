using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 詰めた k-mer の比較子の検証
    /// </summary>
    public class KmerComparerTests
    {
        #region 公開メソッド

        /// <summary>
        /// GT の繰り返しと、その 2 塩基違いは、値がすべて違い、ハッシュもほとんど重ならない (既定のハッシュでは多くが重なる)
        /// </summary>
        [Fact]
        public void 繰り返しの2塩基違いのハッシュが散らばる()
        {
            var l_値群 = Get_2塩基違いの値群(25).ToHashSet();
            // 25 か所から 2 か所を選び、それぞれ 3 通りに替える
            Assert.Equal(300 * 9, l_値群.Count);
            Assert.InRange(l_値群.Select(static x => ((ulong)x).GetHashCode()).Distinct().Count(), 1, 2_300);
            Assert.InRange(l_値群.Select(static x => KmerComparer.S_共通.GetHashCode((ulong)x)).Distinct().Count(), 2_695, 2_700);
            Assert.InRange(l_値群.Select(static x => KmerComparer.S_共通.GetHashCode(x)).Distinct().Count(), 2_695, 2_700);
        }

        /// <summary>
        /// 両向きの k-mer は、2 つの向きの両方が同じときだけ等しい
        /// </summary>
        [Fact]
        public void 両向きのkmerは両方の向きで比べる()
        {
            var (l_甲, l_乙) = (new 両向きのkmer(1, 2), new 両向きのkmer(1, 3));
            Assert.True(KmerComparer.S_共通.Equals(l_甲, new 両向きのkmer(1, 2)));
            Assert.False(KmerComparer.S_共通.Equals(l_甲, l_乙));
            Assert.Equal(KmerComparer.S_共通.GetHashCode(l_甲), KmerComparer.S_共通.GetHashCode(new 両向きのkmer(1, 2)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// GT の繰り返しの 2 か所を別の塩基に替えた k-mer を、すべて作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns>詰めた値</returns>
        private static IEnumerable<UInt128> Get_2塩基違いの値群(int p_k長)
        {
            var l_元 = Enumerable.Range(0, p_k長).Aggregate(UInt128.Zero, static (x, y) => (x << 2) | (UInt128)(2 + (y & 1)));
            return from l_甲 in Enumerable.Range(0, p_k長)
                   from l_乙 in Enumerable.Range(l_甲 + 1, p_k長 - l_甲 - 1)
                   from l_違い1 in Enumerable.Range(1, 3)
                   from l_違い2 in Enumerable.Range(1, 3)
                   select l_元 ^ ((UInt128)l_違い1 << (2 * l_甲)) ^ ((UInt128)l_違い2 << (2 * l_乙));
        }

        #endregion
    }
}
