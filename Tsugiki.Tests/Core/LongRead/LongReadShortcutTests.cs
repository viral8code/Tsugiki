using Tsugiki.Cores.LongRead;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 計算を省く形が、省かない答えと同じになることのテスト
    /// </summary>
    public class LongReadShortcutTests
    {
        #region 公開メソッド

        // 続きが似ている、途中から離れる、まったく似ていない、短い
        [Theory]
        [InlineData(0.02D, 200)]
        [InlineData(0.15D, 200)]
        [InlineData(0.1D, 60)]
        [InlineData(0.3D, 200)]
        [InlineData(1D, 0)]
        public void 端の延長は表をすべて計算した答えと同じ(double p_誤り率, int p_似ている長さ)
        {
            var l_乱数 = new Random(7);
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_対象 = Get_乱数の列(l_乱数, l_乱数.Next(0, 260));
                List<byte> l_リード = [];
                foreach (var l_塩基 in l_対象.Take(p_似ている長さ))
                {
                    var l_値 = l_乱数.NextDouble() / p_誤り率;
                    if (l_値 >= 1D)
                    {
                        l_リード.Add(l_塩基);
                    }
                    else if (l_値 < 0.6D)
                    {
                        // 置換か、1 塩基の挿入
                        l_リード.AddRange(l_値 < 0.3D ? [(byte)l_乱数.Next(4)] : [l_塩基, (byte)l_乱数.Next(4)]);
                    }
                }

                l_リード.AddRange(Get_乱数の列(l_乱数, l_乱数.Next(0, 300)));

                Assert.Equal(Get_すべて計算した右端(l_対象, [.. l_リード]), ReadAligner.Get_右端(l_対象, [.. l_リード], 0, 0));
            }
        }

        [Fact]
        public void 同じ対象へ続けて当てても別の対象を挟んでも結果は同じ()
        {
            var l_乱数 = new Random(8);
            var l_対象 = Get_乱数の列(l_乱数, 5000);
            var l_別 = Get_乱数の列(l_乱数, 5000);
            var l_集まり = new LongReadSet([l_対象[..3000], l_対象[1000..], l_別[500..4000]], 2);

            var l_初め = Get_位置(l_集まり.Get_当たり群(l_対象));
            Assert.Equal(l_初め, Get_位置(l_集まり.Get_当たり群(l_対象)));
            Assert.NotEqual(l_初め, Get_位置(l_集まり.Get_当たり群(l_別)));
            Assert.Equal(l_初め, Get_位置(l_集まり.Get_当たり群(l_対象)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 当たりを、リードごとの始まりと終わりで表した文字列
        /// </summary>
        private static List<string> Get_位置(List<ReadMapping>[] p_当たり群)
        {
            return [.. p_当たり群.Select(static x => string.Join(",", x.Select(static y => $"{y.A_対象開始}-{y.A_対象終了}")))];
        }

        /// <summary>
        /// 一致 1 点・ほかは 2 点引く延長で、点が最大になる所 (先頭の 200 と 250 塩基の表をすべて計算する)
        /// </summary>
        private static (int A_対象, int A_リード) Get_すべて計算した右端(byte[] p_対象, byte[] p_リード)
        {
            var (l_n, l_m) = (Math.Min(200, p_対象.Length), Math.Min(250, p_リード.Length));
            var l_表 = new int[l_n + 1, l_m + 1];
            var (l_最大, l_位置) = (0, (0, 0));
            for (var l_i = 0; l_i <= l_n; l_i++)
            {
                for (var l_j = 0; l_j <= l_m; l_j++)
                {
                    l_表[l_i, l_j] = l_i == 0 || l_j == 0
                        ? -2 * (l_i + l_j)
                        : Math.Max(l_表[l_i - 1, l_j - 1] + (p_対象[l_i - 1] == p_リード[l_j - 1] ? 1 : -2), Math.Max(l_表[l_i - 1, l_j], l_表[l_i, l_j - 1]) - 2);
                    if (l_表[l_i, l_j] > l_最大)
                    {
                        (l_最大, l_位置) = (l_表[l_i, l_j], (l_i, l_j));
                    }
                }
            }

            return l_位置;
        }

        /// <summary>
        /// 乱数の符号の列
        /// </summary>
        private static byte[] Get_乱数の列(Random p_乱数, int p_長さ)
        {
            return [.. Enumerable.Range(0, p_長さ).Select(_ => (byte)p_乱数.Next(4))];
        }

        #endregion
    }
}
