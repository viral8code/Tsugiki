using System.Diagnostics;
using Tsugiki.Commons;
using Tsugiki.Cores.Preprocessing;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;
using Xunit.Abstractions;

namespace Tsugiki.Tests.Utility
{
    /// <summary>
    /// 差分更新の正確性と合成データでの処理費用を検証する
    /// </summary>
    /// <param name="p_出力">テストログ</param>
    public class RollingKmerTests(ITestOutputHelper p_出力)
    {
        #region 定数

        /// <summary>
        /// 項目 NRYACGT
        /// </summary>
        private const string C_項目_NRYACGT = "NRYACGT";

        /// <summary>
        /// 塩基配列 NN
        /// </summary>
        private const string C_塩基配列_NN = "NN";

        /// <summary>
        /// 長さ
        /// </summary>
        private const int C_長さ = 139;

        /// <summary>
        /// k長
        /// </summary>
        private const int C_k長 = 135;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 128 塩基を超える窓を、境界長と曖昧塩基を含めて従来の正規形キーと比較する
        /// </summary>
        /// <param name="p_長さ">窓の長さ</param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        [InlineData(128)]
        [InlineData(129)]
        [InlineData(135)]
        [InlineData(139)]
        [InlineData(159)]
        [InlineData(160)]
        [InlineData(161)]
        [InlineData(192)]
        [InlineData(250)]
        public void V_長い窓を従来キーと比較(int p_長さ)
        {
            var l_配列 = Get_合成配列(900) + C_項目_NRYACGT + Get_合成配列(900) + Util.V_逆相補(Get_合成配列(400));
            var l_窓 = new WideRollingKmer(p_長さ);
            for (var l_配列の位置 = 0; l_配列の位置 < l_配列.Length; l_配列の位置++)
            {
                var l_有効 = l_窓.Is成功_追加(l_配列[l_配列の位置], out var l_キー);
                var l_期待 = l_配列の位置 >= p_長さ - 1 && !l_配列.Substring(l_配列の位置 - p_長さ + 1, p_長さ).Any(Util.Is曖昧塩基);
                Assert.Equal(l_期待, l_有効);
                if (l_期待)
                {
                    Assert.Equal(new KmerKey(l_配列.AsSpan(l_配列の位置 - p_長さ + 1, p_長さ)).Get_正規形(), l_キー);
                }
            }
        }

        /// <summary>
        /// 切り離したキーは窓を進めても変わらない
        /// </summary>
        [Fact]
        public void V_複製したキーは窓の更新に引きずられない()
        {
            var l_配列 = Get_合成配列(200);
            var l_窓 = new WideRollingKmer(139);
            KmerKey? l_保存 = null;
            for (var l_配列の位置 = 0; l_配列の位置 < l_配列.Length; l_配列の位置++)
            {
                if (l_窓.Is成功_追加(l_配列[l_配列の位置], out var l_キー) && l_保存 is null)
                {
                    l_保存 = l_キー.Get_複製();
                }
            }

            Assert.Equal(new KmerKey(l_配列.AsSpan(0, 139)).Get_正規形(), l_保存);
        }

        /// <summary>
        /// 128 塩基を超える窓で、窓ごとにキーを作る従来の方法と差分更新の時間と確保量を記録する
        /// </summary>
        [Fact]
        public void V_長い窓の速度を記録()
        {
            var l_配列 = Get_合成配列(200_000);
            HashSet<KmerKey> l_集合 = [];
            var l_確保前 = GC.GetAllocatedBytesForCurrentThread();
            var l_時計 = Stopwatch.StartNew();
            var l_従来数 = 0;
            for (var l_配列の位置 = 0; l_配列の位置 + C_長さ <= l_配列.Length; l_配列の位置++)
            {
                l_従来数 += l_集合.Contains(new KmerKey(l_配列.AsSpan(l_配列の位置, C_長さ)).Get_正規形()) ? 1 : 0;
            }

            var l_従来時間 = l_時計.Elapsed.TotalMilliseconds;
            var l_従来確保 = GC.GetAllocatedBytesForCurrentThread() - l_確保前;
            l_確保前 = GC.GetAllocatedBytesForCurrentThread();
            l_時計.Restart();
            var l_更新数 = 0;
            var l_窓 = new WideRollingKmer(C_長さ);
            foreach (var l_塩基 in l_配列)
            {
                if (l_窓.Is成功_追加(l_塩基, out var l_キー))
                {
                    l_更新数 += l_集合.Contains(l_キー) ? 1 : 0;
                }
            }

            var l_更新時間 = l_時計.Elapsed.TotalMilliseconds;
            var l_更新確保 = GC.GetAllocatedBytesForCurrentThread() - l_確保前;
            Assert.Equal(l_従来数, l_更新数);
            p_出力.WriteLine($"k={C_長さ}: baseline={l_従来時間:F1} ms/{l_従来確保} B, rolling={l_更新時間:F1} ms/{l_更新確保} B, ratio={l_従来時間 / l_更新時間:F2}");
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 機密データを使わない再現可能な塩基列を作る
        /// </summary>
        /// <param name="p_長さ">配列長</param>
        /// <returns>合成配列</returns>
        private static string Get_合成配列(int p_長さ)
        {
            var l_乱数 = new Random(912);
            return new string(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]).ToArray());
        }

        #endregion
    }
}
