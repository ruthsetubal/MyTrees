/**
 * Login, cadastro e sessão (cookie do Flask-Login, mesma origem).
 * Uso: MyTreesAuth.init({ onAuthenticated(user) { ... } })
 */
(function (window, document) {
    'use strict';

    const $ = id => document.getElementById(id);
    let onAuthenticated = null;

    function showError(msg) {
        const box = $('auth-error');
        if (!box) return;
        box.textContent = msg;
        box.style.display = msg ? 'block' : 'none';
    }

    function setOverlay(visible) {
        const ov = $('auth-overlay');
        if (ov) ov.style.display = visible ? 'flex' : 'none';
    }

    function switchTab(tab) {
        showError('');
        document.querySelectorAll('.auth-tab').forEach(btn => btn.classList.toggle('active', btn.dataset.tab === tab));
        $('login-form').style.display = tab === 'login' ? 'block' : 'none';
        $('register-form').style.display = tab === 'register' ? 'block' : 'none';
    }

    function signedIn(user) {
        showError('');
        setOverlay(false);
        if ($('user-name')) $('user-name').textContent = user.username;
        if ($('user-area')) $('user-area').style.display = 'flex';
        if (typeof onAuthenticated === 'function') onAuthenticated(user);
    }

    async function postJSON(path, body) {
        const res = await fetch('/api' + path, {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            credentials: 'same-origin',
            body: JSON.stringify(body || {}),
        });
        const data = await res.json().catch(() => ({}));
        return { ok: res.ok, data };
    }

    /** Envia o formulário e entra; senão mostra o erro do servidor ou `fallback`. */
    async function submit(path, body, fallback) {
        try {
            const r = await postJSON(path, body);
            if (r.ok && r.data.user) return signedIn(r.data.user);
            showError(r.data.error || fallback);
        } catch (e) {
            showError('Servidor indisponível. Tente de novo em instantes.');
        }
    }

    function handleLogin(e) {
        e.preventDefault();
        showError('');
        const username = $('login-identifier').value.trim();
        const password = $('login-password').value;
        if (!username || !password) return showError('Preencha usuário/e-mail e senha.');
        submit('/login', { username, password, remember: $('login-remember').checked }, 'Não foi possível entrar.');
    }

    function handleRegister(e) {
        e.preventDefault();
        showError('');
        const password = $('register-password').value;
        if (password !== $('register-password2').value) return showError('As senhas não conferem.');
        if (password.length < 8) return showError('A senha deve ter pelo menos 8 caracteres.');
        submit('/register', {
            username: $('register-username').value.trim(),
            email: $('register-email').value.trim(),
            password,
        }, 'Não foi possível criar a conta.');
    }

    async function handleLogout() {
        await postJSON('/logout').catch(() => {});
        window.location.reload();   // reinicia a aplicação e volta ao login
    }

    window.MyTreesAuth = {
        async init(opts) {
            onAuthenticated = (opts && opts.onAuthenticated) || null;
            document.querySelectorAll('.auth-tab').forEach(btn => btn.addEventListener('click', () => switchTab(btn.dataset.tab)));
            if ($('login-form')) $('login-form').addEventListener('submit', handleLogin);
            if ($('register-form')) $('register-form').addEventListener('submit', handleRegister);
            if ($('logout-btn')) $('logout-btn').addEventListener('click', handleLogout);
            try {
                const res = await fetch('/api/me', { credentials: 'same-origin' });
                const data = res.ok ? await res.json() : null;
                if (data && data.user) return signedIn(data.user);
            } catch (e) { /* servidor indisponível: mostra o login */ }
            setOverlay(true);
        },
    };
})(window, document);
