# Setting up GitHub

You need to do this once for each machine you clone on (your laptop, HALI,
...). The PlankTOM repository is public, so you can clone it without any of
this, but you need it to clone the private NEMO5-PlankTOM or to push changes.

1. Create a [GitHub](https://github.com) account if you don't have one. For
   NEMO5-PlankTOM, ask a GreenOcean-UEA organisation owner to add you: the
   repository is private, so you get "Repository not found" until they do.
2. Tell git who you are (this goes into your commits):

   ```bash
   git config --global user.name "Your Name"
   git config --global user.email "you@example.ac.uk"
   ```
3. Create a personal access token. Over HTTPS, git asks for your GitHub
   username and a password, but GitHub doesn't accept your account password
   there: you give it a token instead. On GitHub, go to **Settings → Developer
   settings → Personal access tokens → Tokens (classic) → Generate new token**,
   tick the `repo` scope, choose an expiry date, and copy the token it shows
   (you can't see it again).
4. Save the token on the machine, so git only asks once:

   ```bash
   git config --global credential.helper store
   ```

   The next time you clone or push, enter your GitHub username and paste the
   token as the password. git saves both in `~/.git-credentials` (in plain
   text, readable only by you) and uses them from then on. When the token
   expires, generate a new one and delete the `github.com` line from
   `~/.git-credentials` so git asks again.

   On your own laptop you can skip this step: macOS and Windows git save the
   token in the system keychain automatically.

If you prefer, you can use SSH instead of a token: add an SSH key under
**Settings → SSH and GPG keys** and clone with `git@github.com:` URLs in place
of `https://github.com/`.
