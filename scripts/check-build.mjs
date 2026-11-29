// Fails if the committed pages are not what the source builds today.
import { execFileSync } from 'node:child_process';

execFileSync('npm', ['run', '--silent', 'build'], { stdio: 'inherit' });
const changed = execFileSync('git', ['status', '--porcelain', '--', 'index.html', 'load.html', 'extra/input.html', 'assets'], { encoding: 'utf8' });
if (changed) {
    console.error(`The published pages were out of date:\n${changed}`);
    process.exit(1);
}
console.log('The published pages match the source.');
