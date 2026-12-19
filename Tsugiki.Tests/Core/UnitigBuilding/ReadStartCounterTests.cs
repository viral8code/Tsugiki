using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// ReadStartCounter (配列の上のリードの始まり) のテスト
    /// </summary>
    public class ReadStartCounterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 錨の長さ
        /// </summary>
        private const int C_錨の長さ = 21;

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 40;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 17;

        #endregion

        #region 内部変数

        /// <summary>
        /// 検証用の FASTQ
        /// </summary>
        private readonly string _パス = Path.Combine(Path.GetTempPath(), $"tsugiki_starts_{Guid.NewGuid():N}.fq");

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 検証用の FASTQ を消す
        /// </summary>
        public void Dispose()
        {
            if (File.Exists(this._パス))
            {
                File.Delete(this._パス);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 順鎖のリードは始まりの位置に、逆鎖のリードは 5' 端 (順鎖で見た右端) の位置に数える。環では継ぎ目を跨ぐ錨も置く
        /// </summary>
        [Fact]
        public void Get_リードの始まり_鎖ごとに5端の位置へ数える()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_線状 = Get_乱数配列(l_乱数, 200);
            var l_環 = Get_乱数配列(l_乱数, 300);
            var l_二周 = l_環 + l_環;
            this.V_書き出し([
                l_線状.Substring(10, C_リード長),
                Util.V_逆相補(l_線状.Substring(50, C_リード長)),
                l_二周.Substring(290, C_リード長),
                Util.V_逆相補(l_二周.Substring(280, C_リード長)),
                Get_乱数配列(l_乱数, C_リード長),
            ]);

            var l_結果 = ReadStartCounter.Get_リードの始まり([l_線状, l_環], [false, true], C_錨の長さ, [this._パス]);

            Assert.Equal(1L, l_結果[0].A_順鎖[10]);
            Assert.Equal(1L, l_結果[0].A_逆鎖[50 + C_リード長 - 1]);
            Assert.Equal(2L, l_結果[0].A_総数);
            Assert.Equal(1L, l_結果[1].A_順鎖[290]);
            Assert.Equal(1L, l_結果[1].A_逆鎖[(280 + C_リード長 - 1) % 300]);
            Assert.Equal(200 - C_錨の長さ + 1, l_結果[0].A_置ける位置数);
            Assert.Equal(300, l_結果[1].A_置ける位置数);
        }

        /// <summary>
        /// 2 か所に出る錨には数えず、錨を置ける位置にも入れない
        /// </summary>
        [Fact]
        public void Get_リードの始まり_一意でない錨は数えない()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_共通 = Get_乱数配列(l_乱数, C_錨の長さ);
            var l_a = Get_乱数配列(l_乱数, 50) + l_共通 + Get_乱数配列(l_乱数, 50);
            var l_b = Get_乱数配列(l_乱数, 50) + l_共通 + Get_乱数配列(l_乱数, 50);
            this.V_書き出し([l_a.Substring(50, C_リード長)]);

            var l_結果 = ReadStartCounter.Get_リードの始まり([l_a, l_b], [false, false], C_錨の長さ, [this._パス]);

            Assert.Equal(0L, l_結果[0].A_総数);
            Assert.False(l_結果[0].A_Is錨を置ける[50]);
            Assert.True(l_結果[0].A_Is錨を置ける[49]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードを FASTQ に書く
        /// </summary>
        /// <param name="p_リード群">リードの塩基列</param>
        private void V_書き出し(IEnumerable<string> p_リード群)
        {
            File.WriteAllText(this._パス, string.Concat(p_リード群.Select(static (x, i) => FormattableString.Invariant($"@r{i}\n{x}\n+\n{new string('I', x.Length)}\n"))));
        }

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数配列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(Consts.塩基文字.Length)])]);
        }

        #endregion
    }
}
