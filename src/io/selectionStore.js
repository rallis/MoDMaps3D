// Maps computed from a selection, kept in IndexedDB (too large for localStorage).

function request(mode, run) {
    return new Promise((resolve, reject) => {
        const open = indexedDB.open('modmaps', 1);
        open.onupgradeneeded = () => open.result.createObjectStore('maps');
        open.onerror = () => reject(open.error);
        open.onsuccess = () => {
            const db = open.result;
            const transaction = db.transaction('maps', mode);
            const result = run(transaction.objectStore('maps'));
            transaction.oncomplete = () => {
                db.close();
                resolve(result.result);
            };
            transaction.onerror = transaction.onabort = () => {
                db.close();
                reject(transaction.error);
            };
        };
    });
}

export const putMap = (id, text) => request('readwrite', (store) => store.put(text, id));
export const getMap = (id) => request('readonly', (store) => store.get(id));
