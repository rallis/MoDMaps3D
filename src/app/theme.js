// Light, dark or follow the system. The choice is kept per browser.
import { computed, ref } from 'vue';

export const CHOICES = ['system', 'light', 'dark'];
const media = window.matchMedia('(prefers-color-scheme: dark)');
const systemDark = ref(media.matches);
media.addEventListener('change', (e) => {
    systemDark.value = e.matches;
});

function stored() {
    try {
        const value = localStorage.getItem('theme');
        return CHOICES.includes(value) ? value : 'system';
    } catch {
        return 'system';
    }
}

export const choice = ref(stored());
export const dark = computed(() => (choice.value === 'system' ? systemDark.value : choice.value === 'dark'));

export function setTheme(value, { keep = true } = {}) {
    choice.value = value;
    const root = document.documentElement;
    if (value === 'system') root.removeAttribute('data-theme');
    else root.setAttribute('data-theme', value);
    if (!keep) return;
    try {
        if (value === 'system') localStorage.removeItem('theme');
        else localStorage.setItem('theme', value);
    } catch {
        // the choice lasts until the page is closed
    }
}
setTheme(choice.value, { keep: false });

// Pure blue, black and other dark names disappear on a dark background.
const ON_DARK = { blue: '#5b7cff', black: '#d6dae0', brown: '#cf7f55', purple: '#b975ff', green: '#2fb457', gray: '#9aa3ad' };
export const pointColor = (name, isDark) => (isDark && ON_DARK[name]) || name;
