using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;
using Xunit;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 元のリードで深さを数え直す処理を、1 つずつ数えた答えと比べる
    /// </summary>
    public sealed class OriginalDepthMeterTests : IDisposable
    {
        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Directory.CreateTempSubdirectory("tsugiki-depth-").FullName;

        /// <summary>
        /// テストの前の設定
        /// </summary>
        private readonly Parameters _元の設定 = ConfigurationManager.A_実行時引数;

        #endregion

        #region テストメソッド

        /// <summary>
        /// 頭の 31 塩基が同じで後ろだけ違う k-mer が多く、N を含むリードと逆向きのリードが混ざっても、1 つずつ数えた回数と同じになる
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(63)]
        [InlineData(71)]
        public void 一つずつ数えた答えと同じになる(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_共通 = Get_乱数の配列(l_乱数, 40);
            // 同じ 40 塩基の後ろが違う配列と、短い単位の繰り返しと、自分の逆向きと同じになる配列
            var l_半分 = Get_乱数の配列(l_乱数, 60);
            List<string> l_配列群 = [.. Enumerable.Range(0, 30).Select(_ => l_共通 + Get_乱数の配列(l_乱数, 80)), string.Concat(Enumerable.Repeat("ACG", 40)), l_半分 + Util.V_逆相補(l_半分),];
            List<string> l_リード群 = [];
            for (var l_番 = 0; l_番 < 2_000; l_番++)
            {
                var l_元 = l_配列群[l_乱数.Next(l_配列群.Count)];
                var l_長さ = l_乱数.Next(10, l_元.Length + 1);
                var l_文字 = l_元.Substring(l_乱数.Next(l_元.Length - l_長さ + 1), l_長さ).ToCharArray();
                if (l_番 % 5 == 0)
                {
                    l_文字[l_乱数.Next(l_長さ)] = 'N';
                }

                var l_リード = new string(l_文字);
                l_リード群.Add(l_番 % 2 == 0 || l_番 % 5 == 0 ? l_リード : Util.V_逆相補(l_リード));
            }

            var l_結果 = this.Get_深さ群(p_k長, l_配列群, l_リード群);

            for (var l_番 = 0; l_番 < l_配列群.Count; l_番++)
            {
                var l_窓群 = Enumerable.Range(0, l_配列群[l_番].Length - p_k長 + 1).Select(x => l_配列群[l_番].Substring(x, p_k長)).ToList();
                var l_順 = l_窓群.Select(x => Get_回数(l_リード群, x)).ToList();
                // 回文の k-mer は順の鎖にだけ数える
                var l_逆 = l_窓群.Select(x => Util.V_逆相補(x) == x ? 0 : Get_回数(l_リード群, Util.V_逆相補(x))).ToList();
                Assert.Equal(Get_中央値(l_順.Zip(l_逆, static (x, y) => x + y)), l_結果[l_番].A_合計);
                Assert.Equal(Get_中央値(l_順), l_結果[l_番].A_順鎖);
                Assert.Equal(Get_中央値(l_逆), l_結果[l_番].A_逆鎖);
            }
        }

        /// <summary>
        /// リードに 1 度も出ない配列の深さは 0 になる
        /// </summary>
        [Fact]
        public void リードにない配列は0になる()
        {
            var l_乱数 = new Random(1);
            var l_結果 = this.Get_深さ群(21, [Get_乱数の配列(l_乱数, 50)], [Get_乱数の配列(l_乱数, 100)]);
            Assert.Equal(0D, l_結果[0].A_合計);
        }

        #endregion

        #region 継承メソッド

        /// <inheritdoc/>
        public void Dispose()
        {
            ConfigurationManager.A_実行時引数 = this._元の設定;
            Directory.Delete(this._作業ディレクトリ, recursive: true);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// リードをファイルに書いて、配列ごとの深さを測る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_配列群">測る配列</param>
        /// <param name="p_リード群">リード</param>
        /// <returns>深さ</returns>
        private Tsugiki.Models.UnitigBuilding.鎖ごとの深さ[] Get_深さ群(int p_k長, IReadOnlyList<string> p_配列群, IReadOnlyList<string> p_リード群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = p_k長, A_スレッド数 = 3 };
            var l_パス = Path.Combine(this._作業ディレクトリ, "reads.fastq");
            File.WriteAllLines(l_パス, p_リード群.SelectMany(static x => new[] { "@r", x, "+", new string('I', x.Length), }));
            using var l_索引 = new TrustedKmerIndex(Directory.CreateDirectory(Path.Combine(this._作業ディレクトリ, "index")).FullName, p_k長);
            return new OriginalDepthMeter(l_索引, [l_パス]).Get_深さ群(p_配列群);
        }

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数の配列(Random p_乱数, int p_長さ)
        {
            return string.Create(p_長さ, p_乱数, static (l_文字列, l_乱数) =>
            {
                for (var l_位置 = 0; l_位置 < l_文字列.Length; l_位置++)
                {
                    l_文字列[l_位置] = "ACGT"[l_乱数.Next(4)];
                }
            });
        }

        /// <summary>
        /// リード群に出る回数を、重なりも含めて 1 つずつ数える
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_kmer">k-mer</param>
        /// <returns>回数</returns>
        private static int Get_回数(IReadOnlyList<string> p_リード群, string p_kmer)
        {
            var l_数 = 0;
            foreach (var l_リード in p_リード群)
            {
                for (var l_位置 = l_リード.IndexOf(p_kmer, StringComparison.Ordinal); l_位置 >= 0; l_位置 = l_リード.IndexOf(p_kmer, l_位置 + 1, StringComparison.Ordinal))
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 中央値 (偶数個なら大きいほう)
        /// </summary>
        /// <param name="p_値群">値</param>
        /// <returns>中央値</returns>
        private static double Get_中央値(IEnumerable<int> p_値群)
        {
            var l_並び = p_値群.Order().ToList();
            return l_並び[l_並び.Count / 2];
        }

        #endregion
    }
}
