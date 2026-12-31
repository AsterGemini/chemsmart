import { spawn, spawnSync } from 'node:child_process';
import { existsSync } from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const guiRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const repoRoot = path.resolve(guiRoot, '..');
const backendUrl = 'http://127.0.0.1:8000/api/health';

function fail(message) {
  console.error(message);
  process.exit(1);
}

function run(command, args, cwd) {
  const result = spawnSync(command, args, { cwd, stdio: 'inherit' });
  if (result.status !== 0) {
    fail(`${command} ${args.join(' ')} failed`);
  }
}

function findPython() {
  const candidates = [
    path.join(guiRoot, '.venv', 'bin', 'python'),
    path.join(repoRoot, '.venv', 'bin', 'python'),
    path.join(guiRoot, '.venv', 'Scripts', 'python.exe'),
    path.join(repoRoot, '.venv', 'Scripts', 'python.exe'),
  ];
  return candidates.find((candidate) => existsSync(candidate)) ?? 'python3';
}

function waitForBackend(timeoutMs = 30000) {
  const started = Date.now();
  return new Promise((resolve, reject) => {
    const attempt = () => {
      const request = http.get(backendUrl, (response) => {
        response.resume();
        if (response.statusCode === 200) {
          resolve();
          return;
        }
        retry();
      });
      request.on('error', retry);
    };
    const retry = () => {
      if (Date.now() - started > timeoutMs) {
        reject(new Error('CHEMSMART GUI backend did not become ready on port 8000.'));
        return;
      }
      setTimeout(attempt, 250);
    };
    attempt();
  });
}

const python = findPython();
const tsc = path.join(guiRoot, 'node_modules', '.bin', 'tsc');
const electron = path.join(guiRoot, 'node_modules', '.bin', 'electron');

if (!existsSync(tsc) || !existsSync(electron)) {
  fail('Run npm install in gui/ before npm start.');
}

console.log('Building the local frontend...');
run('npm', ['run', 'frontend:build'], guiRoot);

console.log('Compiling the Electron shell...');
run(tsc, ['-p', 'apps/desktop'], guiRoot);

console.log('Starting the FastAPI backend...');
const backend = spawn(
  python,
  [
    '-m',
    'uvicorn',
    'chemsmart_gui.main:app',
    '--app-dir',
    'apps/backend',
    '--host',
    '127.0.0.1',
    '--port',
    '8000',
  ],
  { cwd: guiRoot, stdio: 'inherit' },
);

backend.on('exit', (code, signal) => {
  if (signal) {
    return;
  }
  if (code && code !== 0) {
    fail(`FastAPI backend exited with code ${code}.`);
  }
});

try {
  await waitForBackend();
} catch (error) {
  backend.kill();
  fail(error instanceof Error ? error.message : String(error));
}

console.log('Backend ready at http://127.0.0.1:8000');

function shutdownBackend() {
  if (!backend.killed) {
    backend.kill();
  }
}

function keepBackendForBrowser(reason) {
  if (reason) {
    console.error(reason);
  }
  console.log('http://127.0.0.1:8000');
}

function linuxDisplayAvailable() {
  return Boolean(process.env.DISPLAY || process.env.WAYLAND_DISPLAY);
}

if (process.platform === 'linux' && !linuxDisplayAvailable()) {
  keepBackendForBrowser(
    'Electron could not start: missing X server or $DISPLAY.',
  );
} else {
  console.log('Opening the Electron window...');

  const electronArgs = ['src/main.js'];
  if (process.platform === 'linux') {
    electronArgs.push(
      '--no-sandbox',
      '--ignore-gpu-blocklist',
      '--enable-webgl',
      '--use-gl=angle',
      '--use-angle=swiftshader',
    );
  }

  const desktop = spawn(electron, electronArgs, {
    cwd: path.join(guiRoot, 'apps', 'desktop'),
    stdio: 'inherit',
    env: {
      ...process.env,
      NODE_ENV: 'production',
      BACKEND_BASE_URL: 'http://127.0.0.1:8000',
    },
  });

  function shutdown() {
    if (!desktop.killed) {
      desktop.kill();
    }
    shutdownBackend();
  }

  desktop.on('error', (error) => {
    keepBackendForBrowser(
      `Electron failed to start: ${error instanceof Error ? error.message : String(error)}`,
    );
  });

  desktop.on('exit', (code, signal) => {
    if (code && code !== 0) {
      keepBackendForBrowser(
        `Electron exited with code ${code}${signal ? ` (${signal})` : ''}.`,
      );
      return;
    }
    shutdown();
    process.exit(code ?? 0);
  });

  process.on('SIGINT', () => {
    shutdown();
    process.exit(0);
  });
  process.on('SIGTERM', () => {
    shutdown();
    process.exit(0);
  });
}

if (process.platform === 'linux' && !linuxDisplayAvailable()) {
  process.on('SIGINT', () => {
    shutdownBackend();
    process.exit(0);
  });
  process.on('SIGTERM', () => {
    shutdownBackend();
    process.exit(0);
  });
}
