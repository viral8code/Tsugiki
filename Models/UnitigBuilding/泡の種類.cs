namespace Tsugiki.Models.UnitigBuilding
{
    /// <summary>
    /// 泡の 2 本の道の違いの種類
    /// </summary>
    internal enum 泡の種類
    {
        /// <summary>
        /// ホモポリマーの長さの 1 塩基のずれ
        /// </summary>
        ホモポリマー,

        /// <summary>
        /// 1 塩基の置換
        /// </summary>
        置換,

        /// <summary>
        /// それ以外 (2 か所以上の置換、ホモポリマーでない挿入や欠失など)。読み誤りとしては潰さない
        /// </summary>
        その他,
    }
}
