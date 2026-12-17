// Saves what is on screen as a PNG: the map by itself, or with the panels over it.
import { saveAs } from 'file-saver';

// What a picture has no use for: controls, search, settings and passing messages.
const CONTROLS = '.stage, .actions, .search, .settings, .point-help, .hint, .toast, .selection-bar, .lasso, .save-home, .close, .back';
// Shown in place of a picture that cannot be fetched, so that the rest is still saved.
const BLANK = 'data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///yH5BAEAAAAALAAAAAABAAEAAAIBRAA7';

export async function takeScreenshot({ viewer, root, panels, name }) {
    // Taken first, before the view can change.
    const picture = viewer.snapshot();
    if (panels) {
        // Loaded only when asked for.
        const { toCanvas } = await import('html-to-image');
        const over = await toCanvas(root, {
            width: root.clientWidth,
            height: root.clientHeight,
            pixelRatio: picture.width / root.clientWidth,
            style: { background: 'transparent' },
            filter: (node) => !node.matches?.(CONTROLS),
            imagePlaceholder: BLANK,
            skipFonts: true, // only the fonts of this computer are used
        });
        picture.getContext('2d').drawImage(over, 0, 0, picture.width, picture.height);
    }
    const blob = await new Promise((resolve) => picture.toBlob(resolve, 'image/png'));
    if (!blob) throw new Error('the browser could not make the picture');
    saveAs(blob, `${name}.png`);
}
