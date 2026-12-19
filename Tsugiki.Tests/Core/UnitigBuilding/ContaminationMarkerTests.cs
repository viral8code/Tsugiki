using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// ContaminationMarker (混入の疑いの印) のテスト
    /// </summary>
    public class ContaminationMarkerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 本体の長さ
        /// </summary>
        private const int C_本体の長さ = 20_000;

        /// <summary>
        /// 本体の 1 位置あたりの始まりの数
        /// </summary>
        private const long C_本体の密度 = 10L;

        /// <summary>
        /// 小さな配列の長さ
        /// </summary>
        private const int C_小さな長さ = 400;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 5;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 本体と繋がらず浅い小さな配列には印を付け、本体には付けない
        /// </summary>
        [Fact]
        public void Get_判定群_繋がらず浅ければ印()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_判定 = Get_判定([(Get_乱数配列(l_乱数, C_本体の長さ), C_本体の密度), (Get_乱数配列(l_乱数, C_小さな長さ), 2L)]);

            Assert.False(l_判定[0].A_Is混入の疑い);
            Assert.Equal(1, l_判定[0].A_成分番号);
            Assert.Equal(1D, l_判定[0].A_相対深さ!.Value, 2);
            Assert.True(l_判定[1].A_Is混入の疑い);
            Assert.Equal(2, l_判定[1].A_成分番号);
            Assert.Equal(0.2D, l_判定[1].A_相対深さ!.Value, 2);
        }

        /// <summary>
        /// 本体と k-1 塩基で繋がる配列は、浅くても印を付けない
        /// </summary>
        [Fact]
        public void Get_判定群_繋がっていれば印なし()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_本体 = Get_乱数配列(l_乱数, C_本体の長さ);
            var l_枝 = l_本体[^(C_k長 - 1)..] + Get_乱数配列(l_乱数, C_小さな長さ);
            var l_判定 = Get_判定([(l_本体, C_本体の密度), (l_枝, 2L)]);

            Assert.False(l_判定[1].A_Is混入の疑い);
            Assert.Equal(1, l_判定[1].A_成分番号);
        }

        /// <summary>
        /// 本体と同じくらいの深さの別成分 (本体の断片や分節) にも、深い別成分にも印を付けない
        /// </summary>
        [Fact]
        public void Get_判定群_浅くない別成分は印なし()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_判定 = Get_判定([(Get_乱数配列(l_乱数, C_本体の長さ), C_本体の密度), (Get_乱数配列(l_乱数, C_小さな長さ), 8L), (Get_乱数配列(l_乱数, C_小さな長さ), 200L)]);

            Assert.False(l_判定[1].A_Is混入の疑い);
            Assert.False(l_判定[2].A_Is混入の疑い);
            Assert.Equal(20D, l_判定[2].A_相対深さ!.Value, 2);
        }

        /// <summary>
        /// 短すぎる配列は判定しない (深さだけ書く)
        /// </summary>
        [Fact]
        public void Get_判定群_短い配列は判定しない()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_判定 = Get_判定([(Get_乱数配列(l_乱数, C_本体の長さ), C_本体の密度), (Get_乱数配列(l_乱数, 150), 1L)]);

            Assert.False(l_判定[1].A_Is混入の疑い);
            Assert.NotNull(l_判定[1].A_相対深さ);
        }

        /// <summary>
        /// 長い別成分は、本体の低被覆の断片かもしれないので、ずっと浅いときだけ印を付ける
        /// </summary>
        [Fact]
        public void Get_判定群_長い別成分はずっと浅いときだけ()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_判定 = Get_判定([(Get_乱数配列(l_乱数, C_本体の長さ), C_本体の密度), (Get_乱数配列(l_乱数, 6_000), 3L), (Get_乱数配列(l_乱数, 6_000), 1L)]);

            Assert.False(l_判定[1].A_Is混入の疑い);
            Assert.True(l_判定[2].A_Is混入の疑い);
        }

        /// <summary>
        /// 本体の成分が全体の半分に満たなければ (本体が断片に切れている)、どれにも印を付けない
        /// </summary>
        [Fact]
        public void Get_判定群_本体が小さければ印なし()
        {
            var l_乱数 = new Random(C_乱数の種);
            List<(string, long)> l_配列群 = [(Get_乱数配列(l_乱数, 3_000), 40L)];
            l_配列群.AddRange(Enumerable.Range(0, 5).Select(_ => (Get_乱数配列(l_乱数, 1_000), 4L)));
            var l_判定 = Get_判定(l_配列群);

            Assert.DoesNotContain(l_判定, static x => x.A_Is混入の疑い);
        }

        /// <summary>
        /// 本体の成分が全体の半分に満たなくても、本体より極端に浅い配列 (宿主の RNA など) には印を付ける
        /// </summary>
        [Fact]
        public void Get_判定群_本体が小さくても極端に浅ければ印()
        {
            var l_乱数 = new Random(C_乱数の種);
            List<(string, long)> l_配列群 = [(Get_乱数配列(l_乱数, 3_000), 100L)];
            l_配列群.AddRange(Enumerable.Range(0, 10).Select(_ => (Get_乱数配列(l_乱数, 1_000), 1L)));
            l_配列群.Add((Get_乱数配列(l_乱数, 1_000), 10L));
            var l_判定 = Get_判定(l_配列群);

            Assert.False(l_判定[0].A_Is混入の疑い);
            Assert.All(l_判定.Skip(1).Take(10), static x => Assert.True(x.A_Is混入の疑い));
            Assert.False(l_判定[11].A_Is混入の疑い);
        }

        /// <summary>
        /// 本体の一部が 2 倍の深さでも (末端反復など)、基準は窓ごとの中央値なので本体の相対深さは 1 のまま
        /// </summary>
        [Fact]
        public void Get_判定群_基準は窓の中央値()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_本体 = Get_乱数配列(l_乱数, C_本体の長さ);
            var l_始まり = Get_平らな始まり(l_本体.Length, C_本体の密度);
            for (var l_位置 = 0; l_位置 < 4_000; l_位置++)
            {
                l_始まり.A_順鎖[l_位置] *= 2L;
            }

            var l_判定 = ContaminationMarker.Get_判定群([l_本体], [l_本体.Length], [l_始まり], C_k長);

            Assert.Equal(1D, l_判定[0].A_相対深さ!.Value, 2);
        }

        /// <summary>
        /// 深さの近い、繋がらない成分 (分節) は本体グループにまとめ、どれにも印を付けず、浅い小さな混入には印を付ける
        /// </summary>
        [Fact]
        public void Get_判定群_分節を本体グループにまとめる()
        {
            var l_乱数 = new Random(C_乱数の種);
            List<(string, long)> l_配列群 = [(Get_乱数配列(l_乱数, 2_300), 10L)];
            foreach (var (l_長さ, l_密度) in new[] { (2_300, 8L), (2_200, 6L), (1_700, 5L), (1_500, 4L), (1_400, 3L), (1_000, 3L), (900, 2L), })
            {
                l_配列群.Add((Get_乱数配列(l_乱数, l_長さ), l_密度));
            }

            l_配列群.Add((Get_乱数配列(l_乱数, 300), 1L));
            var l_判定 = Get_判定(l_配列群);

            Assert.All(l_判定.Take(8), static x => Assert.True(x.A_Is本体グループ && !x.A_Is混入の疑い));
            Assert.False(l_判定[8].A_Is本体グループ);
            Assert.True(l_判定[8].A_Is混入の疑い);
        }

        /// <summary>
        /// 本体と深さの近い断片が多すぎれば (宿主らしい)、本体グループを作らない
        /// </summary>
        [Fact]
        public void Get_判定群_深さの近い断片が多すぎれば本体グループにしない()
        {
            var l_乱数 = new Random(C_乱数の種);
            List<(string, long)> l_配列群 = [(Get_乱数配列(l_乱数, 40_000), 10L)];
            l_配列群.AddRange(Enumerable.Range(0, ContaminationMarker.C_グループに足す成分の上限 + 5).Select(_ => (Get_乱数配列(l_乱数, 1_000), 3L)));
            var l_判定 = Get_判定(l_配列群);

            Assert.DoesNotContain(l_判定, static x => x.A_Is本体グループ);
            Assert.Equal(1D, l_判定[0].A_相対深さ!.Value, 2);
        }

        /// <summary>
        /// 細胞の大きさの浅い背景 (宿主) が読みの大半を占めても、深い少数派 (ウイルス) を本体にし、背景に印を付ける
        /// </summary>
        [Fact]
        public void Get_判定群_宿主の背景より深い少数派を本体にする()
        {
            var l_乱数 = new Random(C_乱数の種);
            List<(string, long)> l_配列群 = [.. Enumerable.Range(0, 12).Select(_ => (Get_乱数配列(l_乱数, 100_000), 2L))];
            l_配列群.AddRange(Enumerable.Range(0, 3).Select(_ => (Get_乱数配列(l_乱数, 3_000), 12L)));
            var l_判定 = Get_判定(l_配列群);

            Assert.All(l_判定.Take(12), static x => Assert.True(x.A_Is混入の疑い && !x.A_Is本体グループ));
            Assert.All(l_判定.Skip(12), static x => Assert.True(x.A_Is本体グループ && !x.A_Is混入の疑い));
            Assert.Equal(1D, l_判定[12].A_相対深さ!.Value, 2);
            Assert.Contains(l_判定.Skip(12), static x => x.A_成分番号 == 1);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列群と、配列ごとの平らな始まりの密度から判定する
        /// </summary>
        /// <param name="p_配列群">配列と 1 位置あたりの始まりの数 (順鎖)</param>
        /// <returns>判定</returns>
        private static List<混入の判定> Get_判定(IReadOnlyList<(string A_配列, long A_密度)> p_配列群)
        {
            return ContaminationMarker.Get_判定群([.. p_配列群.Select(static x => x.A_配列)], [.. p_配列群.Select(static x => x.A_配列.Length)], [.. p_配列群.Select(static x => Get_平らな始まり(x.A_配列.Length, x.A_密度))], C_k長);
        }

        /// <summary>
        /// どの位置にも同じ数だけ順鎖のリードが始まり、どの位置にも錨を置ける始まり
        /// </summary>
        /// <param name="p_長さ">配列の長さ</param>
        /// <param name="p_密度">1 位置あたりの数</param>
        /// <returns>リードの始まり</returns>
        private static リードの始まり Get_平らな始まり(int p_長さ, long p_密度)
        {
            return new リードの始まり([.. Enumerable.Repeat(p_密度, p_長さ)], new long[p_長さ], [.. Enumerable.Repeat(true, p_長さ)]);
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
