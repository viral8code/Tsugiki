namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 線状の配列の端で、直前の配列が逆向きに繰り返している所 (折り返し) を除く
    /// </summary>
    /// <remarks>
    /// 逆転写や増幅では、分子の端で鎖が折り返して自分自身を写すことがあり、そのリードはゲノムの端を越えて逆向きに続く。
    /// 端に届いたリードの多くがこの形だと、折り返した先までゲノムの続きとして延びる。
    /// 除くのは、折り返しが配列の端まで続くときだけなので、除いた塩基は残した側に逆向きで必ずある。
    /// 内側の逆向きの繰り返しは、その先へ続くリードがあるので触らない。
    /// 折り返しの短いものは、パルボウイルスの端のヘアピンのような本物の構造がありうるので残す。
    /// </remarks>
    internal static class FoldbackTrimmer
    {
        #region 定数

        /// <summary>
        /// 除く折り返しの長さの下限 (折り返しの点から端まで)
        /// </summary>
        private const int C_折り返しの下限 = 500;

        /// <summary>
        /// 折り返しが端まで続くとみなす、端の余り
        /// </summary>
        private const int C_端の余裕 = 300;

        /// <summary>
        /// 自分の折り返しとみなす、当たりの両側の区間のずれの上限
        /// </summary>
        private const int C_区間のずれの上限 = 100;

        /// <summary>
        /// 端ごとに除く回数の上限 (折り返しが重なったリードから延びることがある)
        /// </summary>
        private const int C_回数の上限 = 10;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 両端の折り返しを除く
        /// </summary>
        /// <param name="p_配列">線状の配列</param>
        /// <returns>除いた配列、折り返しがなければ null</returns>
        public static byte[]? Get_折り返しを除いた配列(byte[] p_配列)
        {
            var l_配列 = p_配列;
            for (var l_回 = 0; l_回 < C_回数の上限 && Get_残す範囲(l_配列) is { } l_範囲; l_回++)
            {
                l_配列 = l_配列[l_範囲];
            }

            return l_配列.Length < p_配列.Length ? l_配列 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 端まで続く折り返しを 1 つ探し、除いた後に残す範囲を返す
        /// </summary>
        /// <param name="p_配列">線状の配列</param>
        /// <returns>残す範囲、折り返しがなければ null</returns>
        private static Range? Get_残す範囲(byte[] p_配列)
        {
            var l_長さ = p_配列.Length;
            foreach (var l_当たり in new MinimizerIndex(p_配列).Get_当たり群(0, Minimizer.Get_目印群(p_配列), l_長さ).Where(static x => x.A_Is逆))
            {
                // リードの側の区間を元の向きに直し、対象の側と同じ区間なら、その真ん中で折り返している
                var l_から = l_長さ - l_当たり.A_リード終了;
                var l_まで = l_長さ - l_当たり.A_リード開始;
                if (Math.Abs(l_から - l_当たり.A_対象開始) > C_区間のずれの上限 || Math.Abs(l_まで - l_当たり.A_対象終了) > C_区間のずれの上限)
                {
                    continue;
                }

                var (l_ループから, l_ループまで) = Get_ループ(p_配列, l_当たり);
                var l_左 = l_当たり.A_対象開始 <= C_端の余裕 ? l_ループから : int.MaxValue;
                var l_右 = l_当たり.A_対象終了 >= l_長さ - C_端の余裕 ? l_長さ - l_ループまで : int.MaxValue;

                // 両端まで続くなら、短い方を除く
                var l_除く長さ = Math.Min(l_左, l_右);
                if (l_除く長さ == int.MaxValue || l_除く長さ < C_折り返しの下限)
                {
                    continue;
                }

                return l_左 < l_右 ? l_ループから.. : ..l_ループまで;
            }

            return null;
        }

        /// <summary>
        /// 折り返しの間の、対にならない塩基 (ループ) の範囲
        /// </summary>
        /// <remarks>
        /// 鎖は、分子の端まで写した後、少し戻った所から折り返す。間の塩基は分子の端の本物の配列なので、残す側に入れる。
        /// </remarks>
        /// <param name="p_配列">配列</param>
        /// <param name="p_当たり">自分への逆向きの当たり</param>
        /// <returns>ループの始まりと終わり (含まない)。対にならない塩基がなければ同じ位置</returns>
        private static (int A_から, int A_まで) Get_ループ(byte[] p_配列, ReadMapping p_当たり)
        {
            // 対になる 2 つの目印のうち、いちばん内側のもの
            var (l_間, l_左, l_右) = (int.MaxValue, 0, 0);
            for (var l_番 = 0; l_番 < p_当たり.A_対象位置群.Length; l_番++)
            {
                var l_片側 = p_当たり.A_対象位置群[l_番];
                var l_もう片側 = p_配列.Length - Minimizer.C_k長 - p_当たり.A_リード位置群[l_番];
                if (Math.Abs(l_片側 - l_もう片側) < l_間)
                {
                    (l_間, l_左, l_右) = (Math.Abs(l_片側 - l_もう片側), Math.Min(l_片側, l_もう片側), Math.Max(l_片側, l_もう片側));
                }
            }

            var l_から = l_左 + Minimizer.C_k長;
            var l_まで = l_右;
            if (l_から >= l_まで)
            {
                var l_点 = (l_から + l_まで) / 2;
                return (l_点, l_点);
            }

            // 目印は飛び飛びなので、対になる塩基が続く間は内側へ詰める
            while (l_から < l_まで && p_配列[l_から] == 3 - p_配列[l_まで - 1])
            {
                l_から++;
                l_まで--;
            }

            return l_から < l_まで ? (l_から, l_まで) : ((l_から + l_まで) / 2, (l_から + l_まで) / 2);
        }

        #endregion
    }
}
