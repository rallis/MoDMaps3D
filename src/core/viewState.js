// Writing what is on screen into the address, and reading it back.

const through = async (bytes, stream) =>
    new Uint8Array(await new Response(new Blob([bytes]).stream().pipeThrough(stream)).arrayBuffer());

/**
 * Any set of points as short text: one bit per point of the map, compressed.
 * Neighbouring points compress to very little.
 */
export async function encodePick(indices, size) {
    const bits = new Uint8Array(Math.ceil(size / 8));
    for (const i of indices) bits[i >> 3] |= 1 << (i & 7);
    const packed = await through(bits, new CompressionStream('deflate-raw'));
    let text = '';
    for (const byte of packed) text += String.fromCharCode(byte);
    return btoa(text).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
}

export async function decodePick(text, size) {
    const packed = Uint8Array.from(atob(text.replace(/-/g, '+').replace(/_/g, '/')), (c) => c.charCodeAt(0));
    const bits = await through(packed, new DecompressionStream('deflate-raw'));
    if (bits.length !== Math.ceil(size / 8)) throw new Error('the link was made for a different version of this map');
    const indices = [];
    for (let i = 0; i < size; i++) {
        if (bits[i >> 3] & (1 << (i & 7))) indices.push(i);
    }
    return indices;
}

/** [[name, value]] as a query string. '+' stays '+', as map names contain it. */
export const query = (pairs) =>
    pairs.map(([name, value]) => `${name}=${encodeURIComponent(value).replace(/%2B/g, '+').replace(/%2F/g, '/')}`).join('&');
