using Tsugiki.Cores.Preprocessing;

namespace Tsugiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// ReadNormalizer (深さの間引き) のテスト
    /// </summary>
    public class ReadNormalizerTests
    {
        #region 定数

        /// <summary>
        /// 目標の深さ
        /// </summary>
        private const ulong C_目標 = 100UL;

        /// <summary>
        /// 残す割合を確かめるのに使うリードの数
        /// </summary>
        private const int C_試す数 = 200_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 深さの見積りは延べ数で重みを付けた中央値で、数の多い誤りの k-mer に引っ張られない
        /// </summary>
        [Fact]
        public void Get_深さの見積り_誤りのkmerに引っ張られない()
        {
            var l_ヒストグラム = new Dictionary<ulong, long>
            {
                [1UL] = 5_000_000L,
                [2UL] = 400_000L,
                [3UL] = 50_000L,
                [4_900UL] = 10_000L,
                [5_000UL] = 20_000L,
                [5_100UL] = 10_000L,
            };

            Assert.Equal(5_000UL, ReadNormalizer.Get_深さの見積り(l_ヒストグラム));
        }

        /// <summary>
        /// 誤りの延べ数が本物を上回っても、誤りの裾と本物の山の間に谷があれば、谷から上で深さを見積もる
        /// </summary>
        [Fact]
        public void Get_深さの見積り_誤りが多くても谷から上で見積もる()
        {
            // インフルエンザ PR8 の ERR2096902 (数千倍、誤りの延べ数が本物の 2 倍ほど) の形をまねる
            var l_ヒストグラム = new Dictionary<ulong, long>
            {
                [2UL] = 15_000_000L,
                [4UL] = 2_000_000L,
                [8UL] = 400_000L,
                [16UL] = 130_000L,
                [64UL] = 25_000L,
                [256UL] = 6_000L,
                [1_000UL] = 4_000L,
                [2_500UL] = 3_000L,
                [5_000UL] = 1_000L,
            };

            var l_深さ = ReadNormalizer.Get_深さの見積り(l_ヒストグラム);
            Assert.InRange(l_深さ, 1_000UL, 5_000UL);
        }

        /// <summary>
        /// 谷のない (誤りの裾がそのまま減っていく) ヒストグラムでは、これまでどおり全体の中央値で見積もる
        /// </summary>
        [Fact]
        public void Get_深さの見積り_谷がなければ全体の中央値()
        {
            var l_ヒストグラム = new Dictionary<ulong, long> { [2UL] = 1_000L, [3UL] = 500L, [5UL] = 100L, [9UL] = 10L, };
            Assert.Equal(3UL, ReadNormalizer.Get_深さの見積り(l_ヒストグラム));
        }

        /// <summary>
        /// 数える k-mer がなければ深さは 0
        /// </summary>
        [Fact]
        public void Get_深さの見積り_1回だけなら0()
        {
            Assert.Equal(0UL, ReadNormalizer.Get_深さの見積り(new Dictionary<ulong, long> { [1UL] = 10L }));
        }

        /// <summary>
        /// 目標の 2 倍以上の深さのときだけ間引き、目標が 0 なら間引かない
        /// </summary>
        /// <param name="p_深さ">見積もった深さ</param>
        /// <param name="p_目標">目標の深さ</param>
        /// <param name="p_期待">間引くか</param>
        [Theory]
        [InlineData(199UL, 100UL, false)]
        [InlineData(200UL, 100UL, true)]
        [InlineData(50_000UL, 100UL, true)]
        [InlineData(50_000UL, 0UL, false)]
        public void Is間引く_目標の2倍から間引く(ulong p_深さ, ulong p_目標, bool p_期待)
        {
            Assert.Equal(p_期待, ReadNormalizer.Is間引く(p_深さ, p_目標));
        }

        /// <summary>
        /// 目標以下の深さのリードはすべて残す (浅い領域を薄くしない)
        /// </summary>
        [Fact]
        public void Is残す_浅いリードはすべて残す()
        {
            Assert.All(Enumerable.Range(0, 1_000), x => Assert.True(ReadNormalizer.Is残す((ulong)x, C_目標, C_目標)));
            Assert.All(Enumerable.Range(0, 1_000), x => Assert.True(ReadNormalizer.Is残す((ulong)x, 0UL, C_目標)));
        }

        /// <summary>
        /// 深いリードは、およそ目標 / 深さ の割合で残る
        /// </summary>
        /// <param name="p_深さ">リードの深さ</param>
        [Theory]
        [InlineData(200UL)]
        [InlineData(1_000UL)]
        [InlineData(20_000UL)]
        public void Is残す_深いリードは目標の割合で残る(ulong p_深さ)
        {
            var l_残った数 = Enumerable.Range(0, C_試す数).Count(x => ReadNormalizer.Is残す((ulong)x, p_深さ, C_目標));
            var l_期待 = C_試す数 * (double)C_目標 / p_深さ;
            Assert.InRange(l_残った数, l_期待 * 0.9D, l_期待 * 1.1D);
        }

        /// <summary>
        /// 残すかどうかは通し番号で決まり、何度呼んでも同じ
        /// </summary>
        [Fact]
        public void Is残す_同じ通し番号なら同じ判定()
        {
            var l_1回目 = Enumerable.Range(0, 10_000).Select(x => ReadNormalizer.Is残す((ulong)x, 3_000UL, C_目標)).ToList();
            var l_2回目 = Enumerable.Range(0, 10_000).Select(x => ReadNormalizer.Is残す((ulong)x, 3_000UL, C_目標)).ToList();
            Assert.Equal(l_1回目, l_2回目);
        }

        /// <summary>
        /// 誤りで壊れた k-mer が大半でも、確かな k-mer だけから深さを見積もる
        /// </summary>
        [Fact]
        public void Get_リードの深さ_壊れたkmerを除く()
        {
            List<ulong> l_値群 = [.. Enumerable.Repeat(3UL, 120), .. Enumerable.Repeat(5_000UL, 50), 5_100UL, 4_900UL];
            Assert.Equal(5_000UL, ReadNormalizer.Get_リードの深さ(l_値群));
            Assert.Equal(0UL, ReadNormalizer.Get_リードの深さ([0UL, 0UL]));
            Assert.Equal(0UL, ReadNormalizer.Get_リードの深さ([]));
        }

        /// <summary>
        /// 中央値は並べた中ほど (偶数個なら下側)、空なら 0
        /// </summary>
        [Fact]
        public void Get_中央値_中ほどの値()
        {
            Assert.Equal(0UL, ReadNormalizer.Get_中央値([]));
            Assert.Equal(5UL, ReadNormalizer.Get_中央値([9UL, 1UL, 5UL]));
            Assert.Equal(3UL, ReadNormalizer.Get_中央値([1UL, 3UL, 900UL, 4UL]));
        }

        #endregion
    }
}
