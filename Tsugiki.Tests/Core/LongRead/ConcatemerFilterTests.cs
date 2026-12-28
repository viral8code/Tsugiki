using Tsugiki.Cores.LongRead;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 短い配列が連なったリードを除くテスト
    /// </summary>
    public class ConcatemerFilterTests
    {
        #region 定数

        /// <summary>
        /// 実データで連なっていたプライマー
        /// </summary>
        private const string C_プライマー = "GACCATCTAGCGACCTCCAC";

        #endregion

        #region 公開メソッド

        // 1 つの k-mer が 3 回出れば、その 3 つ分を数える (12 塩基の間を挟むので、ほかの k-mer は 1 回ずつ)
        [Fact]
        public void 繰り返しの割合は3回以上出るkmerだけを両向きで数える()
        {
            const string C_単位 = "GATTACAGCCTGA";
            var l_二回 = LongSequence.Get_符号列(C_単位 + "CCCGTTAAGGTC" + C_単位);
            var l_三回 = LongSequence.Get_符号列(C_単位 + "CCCGTTAAGGTC" + C_単位 + "ATGCCAAACTTG" + LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(C_単位))));

            Assert.Equal(0D, ConcatemerFilter.Get_繰り返しの割合(l_二回));
            Assert.Equal(3D / (l_三回.Length - 12), ConcatemerFilter.Get_繰り返しの割合(l_三回), 10);
            Assert.Equal(0D, ConcatemerFilter.Get_繰り返しの割合(new byte[5]));
        }

        [Theory]
        [InlineData(6, 4, 4)]
        [InlineData(5, 5, 10)]
        [InlineData(1, 9, 10)]
        public void 連なりが半分を超えるときだけ除く(int p_連なりの数, int p_ほかの数, int p_残る数)
        {
            var l_乱数 = new Random(1);
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < p_連なりの数; l_番++)
            {
                l_リード群.Add(LongSequence.Get_符号列(string.Concat(Enumerable.Range(0, 50).Select(_ => C_プライマー + Get_乱数の配列(l_乱数, 6)))));
            }

            for (var l_番 = 0; l_番 < p_ほかの数; l_番++)
            {
                l_リード群.Add(LongSequence.Get_符号列(Get_乱数の配列(l_乱数, 1500)));
            }

            var l_結果 = ConcatemerFilter.Get_連なりを除いたリード群(l_リード群, 1000, 2);

            Assert.Equal(p_残る数, l_結果.Count);
            Assert.Equal(l_リード群[^p_ほかの数..], l_結果[^p_ほかの数..]);
        }

        [Fact]
        public void 連なりの間に挟まった長い断片は残す()
        {
            var l_乱数 = new Random(2);
            string Get_連なり()
            {
                return string.Concat(Enumerable.Range(0, 30).Select(_ => C_プライマー + Get_乱数の配列(l_乱数, 6)));
            }

            var l_断片 = Get_乱数の配列(l_乱数, 1500);
            List<byte[]> l_リード群 = [.. Enumerable.Range(0, 20).Select(_ => LongSequence.Get_符号列(Get_連なり() + Get_連なり()))];
            l_リード群.Add(LongSequence.Get_符号列(Get_連なり() + l_断片 + Get_連なり()));
            l_リード群.Add(LongSequence.Get_符号列(Get_連なり() + l_断片[..500] + Get_連なり()));

            var l_結果 = LongSequence.Get_文字列(Assert.Single(ConcatemerFilter.Get_連なりを除いたリード群(l_リード群, 1000, 2)));

            // 両脇に、連なりの間の 6 塩基とプライマーの端が少し付くことがある
            Assert.Contains(l_断片[10..^10], l_結果, StringComparison.Ordinal);
            Assert.InRange(l_結果.Length, 1480, 1530);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[p_乱数.Next(4)]));
        }

        #endregion
    }
}
