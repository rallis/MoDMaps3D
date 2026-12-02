// What is recorded in Google Analytics beyond page loads. Never send anything a
// person typed or chose: no names, accessions, search text or selections.
// gtag is set up in the page; without it (blocked, or not loaded) nothing happens.
const send = (name, details) => window.gtag?.('event', name, details);

/** A homepage tab opened without loading a page. */
export function trackTab(id, label) {
    const { origin, pathname } = window.location;
    send('page_view', {
        page_location: `${origin}${pathname}${id === 'explore' ? '' : `#${id}`}`,
        page_title: `MoDMaps3D - ${label}`,
    });
}

/** from: 'sequences' (NCBI or FASTA) or 'selection' (points of a map). */
export const trackBuilt = (from, points) => send('map_built', { built_from: from, points });

export const trackShared = () => send('view_shared', {});
