namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// アダプターを切るかどうか
    /// </summary>
    internal enum アダプター切り
    {
        /// <summary>
        /// 標本でアダプターの読み抜けが一定の割合以上あるライブラリだけ切る
        /// </summary>
        自動 = 0,

        /// <summary>
        /// 割合によらずペアエンドのライブラリを切る (試験用)
        /// </summary>
        常に = 1,

        /// <summary>
        /// 切らない (読み抜けが多ければ警告だけ)
        /// </summary>
        しない = 2,
    }
}
