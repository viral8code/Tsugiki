namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 組み立てに使うリードと、その目印
    /// </summary>
    internal sealed class LongReadSet
    {
        #region 定数

        /// <summary>
        /// 目印の出現回数を数える表の大きさ (2 の冪の指数)
        /// </summary>
        private const int C_数える表の指数 = 24;

        /// <summary>
        /// 目印からリードを引く索引の、区画の数 (2 の冪の指数)
        /// </summary>
        private const int C_区画の指数 = 22;

        /// <summary>
        /// この長さより短い対象には、目印を分け合うリードだけを当てる
        /// </summary>
        private const int C_絞る対象の長さ = 20000;

        /// <summary>
        /// 当てる候補にする、対象と分け合う目印の数の下限
        /// </summary>
        private const int C_分け合う数の下限 = 3;

        #endregion

        #region 内部変数

        /// <summary>
        /// リードの目印
        /// </summary>
        private readonly ulong[][] _目印群;

        /// <summary>
        /// 区画ごとの、リード番号の一覧の始まり
        /// </summary>
        private readonly int[] _区画の始まり;

        /// <summary>
        /// 区画の順に並べたリード番号 (目印 1 つにつき 1 つ)
        /// </summary>
        private readonly int[] _区画のリード;

        /// <summary>
        /// 並列の数
        /// </summary>
        private readonly ParallelOptions _並列;

        /// <summary>
        /// 直前に当てた対象と、その結果 (切る所を探す、磨く、形を決めるの順に、同じ配列へ続けて当てる)
        /// </summary>
        /// <remarks>深いデータでは結果が 1 GB を超えるので、メモリが要るときに手放せるよう弱く持つ</remarks>
        private readonly WeakReference<Tuple<byte[], List<ReadMapping>[]>?> _直前 = new(null);

        #endregion

        #region プロパティ

        /// <summary>
        /// リードの符号の列
        /// </summary>
        public IReadOnlyList<byte[]> A_リード群 { get; }

        /// <summary>
        /// リードの深さの目安 (目印の、全リードでの出現回数の中央値)
        /// </summary>
        public int[] A_深さ群 { get; }

        /// <summary>
        /// 端どうしがくっついたリードが多いと分かっていて、組んだ配列も継ぎ目で切るか
        /// </summary>
        public bool A_Is継ぎ目で切る { get; init; }

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 目印を取り、深さの目安を数える
        /// </summary>
        /// <param name="p_リード群">リードの符号の列</param>
        /// <param name="p_スレッド数">スレッド数</param>
        public LongReadSet(IReadOnlyList<byte[]> p_リード群, int p_スレッド数)
        {
            this.A_リード群 = p_リード群;
            this._並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, p_スレッド数) };
            var l_目印群 = new ulong[p_リード群.Count][];
            _ = Parallel.For(0, p_リード群.Count, this._並列, x => l_目印群[x] = Minimizer.Get_目印群(p_リード群[x]));
            this._目印群 = l_目印群;

            var l_表 = new int[1 << C_数える表の指数];
            foreach (var l_一覧 in l_目印群)
            {
                foreach (var l_目印 in l_一覧)
                {
                    l_表[(uint)(l_目印 >> 32) & ((1 << C_数える表の指数) - 1)]++;
                }
            }

            (this._区画の始まり, this._区画のリード) = Get_区画(l_目印群);

            this.A_深さ群 = new int[p_リード群.Count];
            _ = Parallel.For(0, p_リード群.Count, this._並列, x =>
            {
                var l_数 = new int[l_目印群[x].Length];
                for (var l_番 = 0; l_番 < l_数.Length; l_番++)
                {
                    l_数[l_番] = l_表[(uint)(l_目印群[x][l_番] >> 32) & ((1 << C_数える表の指数) - 1)];
                }

                Array.Sort(l_数);
                this.A_深さ群[x] = l_数.Length == 0 ? 0 : l_数[l_数.Length / 2];
            });
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 対象の配列に当たるリードを探し、リードごとの当たりを返す
        /// </summary>
        /// <param name="p_対象">符号の列</param>
        /// <returns>リードの番号の順の当たり (当たらないリードは空)。使い回すので書き換えない</returns>
        public List<ReadMapping>[] Get_当たり群(ReadOnlySpan<byte> p_対象)
        {
            if (this._直前.TryGetTarget(out var l_前) && p_対象.SequenceEqual(l_前.Item1))
            {
                return l_前.Item2;
            }

            var l_索引 = new MinimizerIndex(p_対象);
            var l_候補 = p_対象.Length < C_絞る対象の長さ ? this.Get_候補(p_対象) : null;
            var l_結果 = new List<ReadMapping>[this.A_リード群.Count];
            _ = Parallel.For(0, this.A_リード群.Count, this._並列, x => l_結果[x] = l_候補 is null || l_候補[x] ? l_索引.Get_当たり群(x, this._目印群[x], this.A_リード群[x].Length) : []);
            this._直前.SetTarget(Tuple.Create(p_対象.ToArray(), l_結果));
            return l_結果;
        }

        /// <summary>
        /// 一部のリードだけの集まりを作る
        /// </summary>
        /// <param name="p_番号群">使うリードの番号</param>
        /// <returns>番号の順に並べた集まり</returns>
        public LongReadSet Get_一部(IReadOnlyList<int> p_番号群)
        {
            return new LongReadSet([.. p_番号群.Select(x => this.A_リード群[x])], this._並列.MaxDegreeOfParallelism) { A_Is継ぎ目で切る = this.A_Is継ぎ目で切る };
        }

        /// <summary>
        /// 当たりの向きに揃えたリード
        /// </summary>
        /// <param name="p_当たり">当たり</param>
        /// <returns>符号の列</returns>
        public byte[] Get_向きを揃えたリード(ReadMapping p_当たり)
        {
            return p_当たり.A_Is逆 ? LongSequence.Get_逆相補(this.A_リード群[p_当たり.A_リード]) : this.A_リード群[p_当たり.A_リード];
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 目印の区画からリード番号を引く索引を作る
        /// </summary>
        /// <param name="p_目印群">リードの目印</param>
        /// <returns>区画の始まりと、区画の順のリード番号</returns>
        private static (int[] A_始まり, int[] A_リード) Get_区画(ulong[][] p_目印群)
        {
            const uint C_区画のマスク = (1U << C_区画の指数) - 1U;
            var l_始まり = new int[(1 << C_区画の指数) + 1];
            foreach (var l_一覧 in p_目印群)
            {
                foreach (var l_目印 in l_一覧)
                {
                    l_始まり[((uint)(l_目印 >> 32) & C_区画のマスク) + 1]++;
                }
            }

            for (var l_区画 = 1; l_区画 < l_始まり.Length; l_区画++)
            {
                l_始まり[l_区画] += l_始まり[l_区画 - 1];
            }

            var l_次 = (int[])l_始まり.Clone();
            var l_リード = new int[l_始まり[^1]];
            for (var l_番号 = 0; l_番号 < p_目印群.Length; l_番号++)
            {
                foreach (var l_目印 in p_目印群[l_番号])
                {
                    l_リード[l_次[(uint)(l_目印 >> 32) & C_区画のマスク]++] = l_番号;
                }
            }

            return (l_始まり, l_リード);
        }

        /// <summary>
        /// 対象と目印をいくつも分け合うリードに印を付ける (区画が同じ別の目印も数えるので、当たらないリードも混じる)
        /// </summary>
        /// <param name="p_対象">符号の列</param>
        /// <returns>リードごとの印</returns>
        private bool[] Get_候補(ReadOnlySpan<byte> p_対象)
        {
            var l_数 = new int[this.A_リード群.Count];
            var l_結果 = new bool[this.A_リード群.Count];
            foreach (var l_目印 in Minimizer.Get_目印群(p_対象))
            {
                var l_区画 = (int)((uint)(l_目印 >> 32) & ((1U << C_区画の指数) - 1U));
                for (var l_位置 = this._区画の始まり[l_区画]; l_位置 < this._区画の始まり[l_区画 + 1]; l_位置++)
                {
                    var l_番号 = this._区画のリード[l_位置];
                    l_結果[l_番号] = ++l_数[l_番号] >= C_分け合う数の下限;
                }
            }

            return l_結果;
        }

        #endregion
    }
}
