// extra/input.html: view the JSON written by the offline MDS scripts.
import { mapFromDataset } from '../core/mapFile.js';
import { saveMap } from '../io/mapStore.js';
import './theme.js';
import './style.css';

document.getElementById('buildmap').addEventListener('click', () => {
    const problem = document.getElementById('problem');
    problem.textContent = '';
    try {
        const data = JSON.parse(document.getElementById('inputmap').value.trim());
        window.location.href = `../load.html?mapid=${saveMap(mapFromDataset(data))}`;
    } catch (error) {
        problem.textContent = `Cannot read this map: ${error.message}`;
    }
});
