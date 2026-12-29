using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// JunctionMarker (離れた 2 か所を直に続けた短い配列に印を付ける) のテスト
    /// </summary>
    public class JunctionMarkerTests
    {
        #region 定数

        /// <summary>
        /// 長い配列
        /// </summary>
        private static readonly string S_長い配列 = Get_乱数配列(3_000, 1);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じ向きの離れた 2 か所を続けた配列に、継ぎ目の両側の位置 (1 から) を書く
        /// </summary>
        [Fact]
        public void 離れた2か所を続けた配列に位置を書く()
        {
            var l_結果 = Get_結果(S_長い配列[100..140] + S_長い配列[2_000..2_040], 0.1D);
            // 継ぎ目の先の塩基がたまたま同じでも、目印は 1 つの場所にしか当たらないので、継ぎ目は 40 塩基ずつの境に決まる
            Assert.Equal(new 継ぎ目の印(1, 140, 2_001, false), l_結果[1].A_継ぎ目);
            Assert.Null(l_結果[0].A_継ぎ目);
            Assert.EndsWith(" junction_of=1 junction_at=140,2001 junction_type=direct", AssemblyApplication.Get_見出し(2, l_結果[1]), StringComparison.Ordinal);
        }

        /// <summary>
        /// 逆相補で書かれていても、書かれた順に位置を書く
        /// </summary>
        [Fact]
        public void 逆相補の配列でも位置を書く()
        {
            Assert.Equal(new 継ぎ目の印(1, 2_001, 140, false), Get_結果(Util.V_逆相補(S_長い配列[100..140] + S_長い配列[2_000..2_040]), 0.1D)[1].A_継ぎ目);
        }

        /// <summary>
        /// 途中で向きが逆になる配列は、近くでも印を付ける
        /// </summary>
        [Fact]
        public void 向きが逆になる配列に印を付ける()
        {
            var l_印 = Get_結果(S_長い配列[500..540] + Util.V_逆相補(S_長い配列[520..560]), 0.1D)[1].A_継ぎ目!;
            Assert.True(l_印.A_Is逆);
            Assert.Equal((540, 560), (l_印.A_手前の位置, l_印.A_先の位置));
        }

        /// <summary>
        /// 続きの配列、短い欠失、深い配列、長い配列の端どうし、混入を疑う長い配列には付けない
        /// </summary>
        [Fact]
        public void 継ぎ目でないものには付けない()
        {
            var l_継ぎ目 = S_長い配列[100..140] + S_長い配列[2_000..2_040];
            Assert.Null(Get_結果(S_長い配列[100..180], 0.1D)[1].A_継ぎ目);
            Assert.Null(Get_結果(S_長い配列[100..140] + S_長い配列[230..270], 0.1D)[1].A_継ぎ目);
            Assert.Null(Get_結果(l_継ぎ目, 0.6D)[1].A_継ぎ目);
            // 継ぎ目の両側に当たるのが、配列の半分に届かない
            Assert.Null(Get_結果(Get_乱数配列(50, 2) + l_継ぎ目 + Get_乱数配列(50, 3), 0.1D)[1].A_継ぎ目);
            Assert.Null(Get_結果(S_長い配列[^40..] + S_長い配列[..40], 0.1D)[1].A_継ぎ目);
            Assert.Null(Get_結果(l_継ぎ目, 0.1D, true)[1].A_継ぎ目);
        }

        /// <summary>
        /// 近くに逆向きのよく似た並びがあるとき、そちらに合うだけの、塩基の違う続きの配列には付けない
        /// </summary>
        [Fact]
        public void 回文に近い所の塩基の違いには付けない()
        {
            var (l_腕, l_間) = (Get_乱数配列(24, 5), Get_乱数配列(8, 6));
            // 長い配列では右の腕だけが 3 塩基違い、短い配列は完全な回文になっている
            var l_違う腕 = l_腕[..6] + Get_違う塩基(l_腕[6]) + l_腕[7..12] + Get_違う塩基(l_腕[12]) + l_腕[13..18] + Get_違う塩基(l_腕[18]) + l_腕[19..];
            var l_長い = S_長い配列[..1_500] + l_腕 + l_間 + Util.V_逆相補(l_違う腕) + S_長い配列[1_500..];
            var l_短い = S_長い配列[1_480..1_500] + l_腕 + l_間 + Util.V_逆相補(l_腕);
            var l_結果 = JunctionMarker.Get_印を付けた配列群([
                new 形を決めた配列(l_長い, 配列の形.断片) { A_混入 = new 混入の判定(1, 1D, false) },
                new 形を決めた配列(l_短い, 配列の形.断片) { A_混入 = new 混入の判定(2, 0.1D, false) },]);
            Assert.Null(l_結果[1].A_継ぎ目);

            static char Get_違う塩基(char p_塩基)
            {
                return p_塩基 == 'A' ? 'C' : 'A';
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 長い配列と短い配列を並べて印を付ける
        /// </summary>
        /// <param name="p_短い配列">短い配列</param>
        /// <param name="p_深さ">短い配列の、長い配列に対する深さ</param>
        /// <param name="p_Is混入">長い配列に混入の疑いの印があるか</param>
        /// <returns>印を付けた 2 本</returns>
        private static List<形を決めた配列> Get_結果(string p_短い配列, double p_深さ, bool p_Is混入 = false)
        {
            return JunctionMarker.Get_印を付けた配列群([
                new 形を決めた配列(S_長い配列, 配列の形.断片) { A_混入 = new 混入の判定(1, 1D, p_Is混入) },
                new 形を決めた配列(p_短い配列, 配列の形.断片) { A_混入 = new 混入の判定(2, p_深さ, false) },]);
        }

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
