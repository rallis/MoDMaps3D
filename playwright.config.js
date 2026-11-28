const { defineConfig, devices } = require('@playwright/test');

const PORT = 8127;

module.exports = defineConfig({
    testDir: 'tests/e2e',
    timeout: 180000,
    expect: { timeout: 60000 },
    fullyParallel: true,
    workers: 2,
    forbidOnly: !!process.env.CI,
    reporter: 'list',
    use: {
        ...devices['Desktop Chrome'],
        baseURL: `http://127.0.0.1:${PORT}`,
        trace: 'off',
    },
    webServer: {
        command: `npx vite --host 127.0.0.1 --port ${PORT} --strictPort`,
        url: `http://127.0.0.1:${PORT}/index.html`,
        reuseExistingServer: false,
        stdout: 'ignore',
        stderr: 'ignore',
    },
});
