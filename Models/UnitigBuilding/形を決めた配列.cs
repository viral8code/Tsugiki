namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 形を決めた配列
    /// </summary>
    /// <param name="A_配列">書き出す塩基列 (環状なら 1 周ぶん、重なりなし)</param>
    /// <param name="A_形">配列の形</param>
    /// <param name="A_末端反復長">末端反復の長さ (末端反復でなければ 0)</param>
    /// <param name="A_Is継ぎ目に枝">環の継ぎ目に短い行き止まりの枝があったか (積み上がりがなくても環状とは決めない)</param>
    /// <param name="A_Is深さで決めた">末端反復を端の積み上がりではなく深さの段差で決めたか (端は内側へずれうる)</param>
    /// <param name="A_Is端の消えるライブラリ">分子の端が残らない作り方 (Tn5) のライブラリで、積み上がりのなさを環状の根拠にできず保留したか</param>
    internal sealed record 形を決めた配列(string A_配列, 配列の形 A_形, int A_末端反復長 = 0, bool A_Is継ぎ目に枝 = false, bool A_Is深さで決めた = false, bool A_Is端の消えるライブラリ = false)
    {
        #region 公開プロパティ

        /// <summary>
        /// 環に閉じず、両端の積み上がりから線状と決めたか
        /// </summary>
        public bool A_Is両端で決めた { get; init; }

        /// <summary>
        /// 混入の判定 (まだ決めていなければ null)
        /// </summary>
        public 混入の判定? A_混入 { get; init; }

        /// <summary>
        /// 配列の中で、読み誤りとみて潰した泡の数
        /// </summary>
        public int A_潰した泡数 { get; init; }

        /// <summary>
        /// 配列に付いていて刈った、折り返しの枝の数
        /// </summary>
        public int A_折り返し数 { get; init; }

        /// <summary>
        /// 配列に付いていて刈った、先が別の所の写しの枝 (サブゲノム RNA の継ぎ目や PCR のキメラ) の数
        /// </summary>
        public int A_渡りの枝の数 { get; init; }

        /// <summary>
        /// 配列の中で、カットオフに届かない浅い k-mer で埋めた隙間の数
        /// </summary>
        public int A_埋めた数 { get; init; }

        /// <summary>
        /// 配列の中で、カットオフに届かない浅い所を別に組んで足した配列の数
        /// </summary>
        public int A_浅い配列の数 { get; init; }

        /// <summary>
        /// 出力に乗らなかったリードだけを、小さい k で別に組んだ配列か
        /// </summary>
        public bool A_Is残りから組んだ { get; init; }

        /// <summary>
        /// 配列の中で、切れ目の両側を 1 本で含むリードで繋いだ所の数
        /// </summary>
        public int A_リードで繋いだ数 { get; init; }

        /// <summary>
        /// 配列の中で、リード対で隣を決めて繋いだ所の数
        /// </summary>
        public int A_対で繋いだ数 { get; init; }

        /// <summary>
        /// 繋いだ所のうち、またぐリード対の数か距離が見込みと合わない所の位置 (配列の頭を 1 とする)
        /// </summary>
        public IReadOnlyList<int> A_疑わしい繋ぎの位置群 { get; init; } = [];

        /// <summary>
        /// 配列を通る多数側の道から、別の配列に書き出した少数側の数
        /// </summary>
        public int A_少数側の数 { get; init; }

        /// <summary>
        /// 配列を通る多数側の道から別の配列に書き出した少数側の、割合の合計
        /// </summary>
        public double A_少数側の割合の合計 { get; init; }

        /// <summary>
        /// 少数側の配列なら、その印 (そうでなければ null)
        /// </summary>
        public 少数側の印? A_少数側 { get; init; }

        /// <summary>
        /// 長いリードで株の違いが見つかった、配列の上の位置 (短いリードで直すときに、片方の株の塩基に寄せないために残す)
        /// </summary>
        public IReadOnlyList<int> A_株の違う位置群 { get; init; } = [];

        /// <summary>
        /// 切ったまま残した泡の枝なら、その印 (そうでなければ null)
        /// </summary>
        public 変異の枝の印? A_変異の枝 { get; init; }

        /// <summary>
        /// 頭の手前に続くと分かっている配列 (分からなければ null)
        /// </summary>
        public 隣の印? A_前の隣 { get; init; }

        /// <summary>
        /// 末尾の先に続くと分かっている配列 (分からなければ null)
        /// </summary>
        public 隣の印? A_次の隣 { get; init; }

        /// <summary>
        /// 長い配列の離れた 2 か所を直に続けた短い配列なら、その印 (そうでなければ null)
        /// </summary>
        public 継ぎ目の印? A_継ぎ目 { get; init; }

        #endregion
    }
}
