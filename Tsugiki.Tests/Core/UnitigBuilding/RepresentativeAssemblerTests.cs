using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Commons;
using Xunit;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 本体が砕けたときに、多数側の並びが 1 本で出ることを確かめる
    /// </summary>
    public class RepresentativeAssemblerTests
    {
        #region テストメソッド

        /// <summary>
        /// 20 塩基おきに 3 割の違いがある混ざりものから、多数側の全長が出る。リードの順番と向きを変えても同じになる
        /// </summary>
        [Fact]
        public void 違いの多い混ざりものから多数側の全長が出る()
        {
            var (l_多数側, l_対群) = Get_混ざりもの();

            var l_結果 = RepresentativeAssembler.Get_代表群(["ACGT"], () => l_対群, 31);
            var l_逆順 = l_対群.AsEnumerable().Reverse().Select(static x => (Util.V_逆相補(x.A_順), x.A_逆)).ToList();
            var l_入れ替えた結果 = RepresentativeAssembler.Get_代表群(["ACGT"], () => l_逆順, 31);

            var l_代表 = Assert.Single(l_結果).A_配列;
            Assert.Contains(l_代表, new[] { l_多数側, Util.V_逆相補(l_多数側), });
            Assert.Equal(l_結果, l_入れ替えた結果);
        }

        /// <summary>
        /// 1,000 塩基以上の本体があれば、リードを読まずに何も作らない
        /// </summary>
        [Fact]
        public void 長い本体があれば作らない()
        {
            Assert.Empty(RepresentativeAssembler.Get_代表群([new string('A', RepresentativeAssembler.C_最短)], static () => throw new InvalidOperationException(), 31));
        }

        /// <summary>
        /// 浅いリードからは作らず、ファイルも書かない
        /// </summary>
        [Fact]
        public void 浅ければ作らない()
        {
            var (_, l_対群) = Get_混ざりもの();

            var l_結果 = RepresentativeAssembler.Get_代表群([], () => l_対群.Take(100), 31);

            Assert.Empty(l_結果);
            var l_場所 = Directory.CreateTempSubdirectory("tsugiki-rep-").FullName;
            RepresentativeAssembler.V_書き出す(l_結果, l_場所);
            Assert.Empty(Directory.GetFiles(l_場所));
            Directory.Delete(l_場所);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 多数側 7 割と、20 塩基おきに違う少数側 3 割のリードを作る (端まで同じ深さになるよう、全長のリードも足す)
        /// </summary>
        /// <returns>多数側の配列と、リードの対</returns>
        private static (string A_多数側, List<(string A_順, string A_逆)> A_対群) Get_混ざりもの()
        {
            var l_乱数 = new Random(99);
            var l_多数側 = string.Concat(Enumerable.Range(0, 3_000).Select(_ => "ACGT"[l_乱数.Next(4)]));
            var l_少数側 = string.Concat(l_多数側.Select(static (x, y) => y % 20 == 10 ? "CGTA"["ACGT".IndexOf(x)] : x));
            List<(string A_順, string A_逆)> l_対群 = [];
            for (var l_番 = 0; l_番 < 8_000; l_番++)
            {
                var l_元 = l_番 % 10 < 7 ? l_多数側 : l_少数側;
                var l_始め = Math.Clamp(l_乱数.Next(-100, l_元.Length), 0, l_元.Length - 100);
                l_対群.Add((l_元.Substring(l_始め, 100), Util.V_逆相補(l_元.Substring(Math.Clamp(l_始め + 100, 0, l_元.Length - 100), 100))));
            }

            return (l_多数側, l_対群);
        }

        #endregion
    }
}
