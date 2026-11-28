// NCBI E-utilities client: spaced requests, retries, clear errors.
import { parseFasta } from '../core/sequence.js';

const BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi';
// NCBI allows 3 requests per second without a key.
export const INTERVAL_MS = 400;

const wait = (ms) => new Promise((resolve) => setTimeout(resolve, ms));

export class NcbiClient {
    constructor({ fetch = (...args) => globalThis.fetch(...args), interval = INTERVAL_MS, retries = 3 } = {}) {
        this.fetch = fetch;
        this.interval = interval;
        this.retries = retries;
    }

    async request(params, accession) {
        const url = `${BASE}?${new URLSearchParams({ ...params, id: accession })}`;
        for (let attempt = 0; ; attempt++) {
            await wait(this.interval);
            let response;
            try {
                response = await this.fetch(url);
            } catch {
                response = null;
            }
            if (response?.ok) return response.text();
            const retry = !response || response.status === 429 || response.status >= 500;
            if (!retry || attempt >= this.retries) {
                const reason = response ? `status ${response.status}` : 'network error';
                throw new Error(`Unable to fetch ${accession} from NCBI (${reason})`);
            }
            await wait(1000 * 2 ** attempt);
        }
    }

    async fasta(accession) {
        const text = await this.request({ db: 'nuccore', rettype: 'fasta', retmode: 'text' }, accession);
        const parsed = parseFasta(text);
        if (!text.trimStart().startsWith('>') || !parsed.sequence) {
            throw new Error(`NCBI returned no sequence for ${accession}`);
        }
        return parsed;
    }

    async taxonomy(accession) {
        const xml = await this.request({ db: 'nucleotide', rettype: 'gb', retmode: 'xml' }, accession);
        return /<GBSeq_taxonomy>(.*)<\/GBSeq_taxonomy>/.exec(xml)?.[1] ?? '';
    }
}
