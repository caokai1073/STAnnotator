# Setting up Codex for STAnnotator

Since version 0.2.66, STAnnotator's agent can be **Codex**, OpenAI's command-line assistant, instead of
[Claude Code](CLAUDE_CODE.md). It runs on your own computer with your own account (ChatGPT, or an OpenAI API key).
The app computes every result itself; Codex reads those results through the app's tools and proposes changes, which
wait in the app until you accept them, exactly as with Claude Code.

You need an agent (Claude Code or Codex) for the agent features only: the **Agent** button, **Refine cell types**
with **Agent review**, **Review**, and **Align with Agent**. Everything else works without one.

The agent's reviews and Refine rounds were developed and evaluated with Claude Code. Codex uses the same tools and
requests; it works the same way, but its advice may differ.

## 1. An account that includes Codex

Codex needs a ChatGPT plan that includes it, or an OpenAI API key (pay per use). Which plans include Codex and how
much they allow is on [OpenAI's Codex pages](https://developers.openai.com/codex).

## 2. Install Codex

### Mac

With [Homebrew](https://brew.sh), in **Terminal**:

```bash
brew install --cask codex
```

Or with Node.js installed: `npm install -g @openai/codex`. Then check, in a new Terminal window:

```bash
codex --version
```

Homebrew installs do not update themselves: run `brew upgrade --cask codex` from time to time (Codex also tells you
when a new version is out).

### Windows

Use **PowerShell opened from the Start menu**: not as administrator, and not a terminal built into another app (such
an app's terminal installs Codex into the app's private folder, where STAnnotator cannot see it).

1. Install **Node.js**, which brings the `npm` command (Homebrew's `brew` is for Macs only). In **PowerShell**:

   ```powershell
   winget install OpenJS.NodeJS.LTS
   ```

   Or download the Windows installer of the **LTS** version from [nodejs.org](https://nodejs.org) and run it with the
   default options.
2. Open a **new** PowerShell window and run:

   ```powershell
   npm.cmd install -g @openai/codex
   codex.cmd --version
   ```

   Type `npm.cmd` and `codex.cmd`, not `npm` and `codex`: PowerShell's default execution policy blocks the latter
   ("running scripts is disabled on this system").

See [OpenAI's Codex pages](https://developers.openai.com/codex) for other ways to install it on Windows.

### Already using Codex in VS Code or Cursor?

The OpenAI extension of VS Code, Cursor or Windsurf carries the same command-line Codex. When `codex` is not
installed otherwise, STAnnotator uses the extension's (the newest one), logged in as the extension is.

### Linux server

The same as on a Mac (`npm install -g @openai/codex`). You need Codex on a server only for the server's web viewer
and its chat box. When you work from the app on your computer with **Local → A server over SSH**, the agent runs on
your computer (its tools run on the server through `ssh`): install it on your computer.

## 3. Log in once

In the terminal, run:

```bash
codex login
```

(On Windows, in PowerShell: `codex.cmd login`.)

It opens your browser: sign in with your ChatGPT account (or use an API key), allow the access, and go back to the
terminal. You stay logged in.

**The model**: Codex uses the model of your own Codex settings (`~/.codex/config.toml`, line `model = ...`), or its
default when that line is not there. If you once set it to a local model you no longer have, Codex cannot answer
("Reconnecting... waiting for network"): remove that line, or choose a model with `/model` in the Codex window.

## 4. Choose Codex in STAnnotator

1. Start STAnnotator. Under **?** → **About**, the line **Codex** says **found** with where it is. If it says
   **not found**, quit the app and start it again (it looks for the agent when it starts).
2. In the box next to **Agent** (on the bar at the top of the map), choose **Codex**. The app keeps the choice on
   this computer; choose a Claude Code entry to go back.
3. Open a sample and click **Agent**.
   - **Mac**: Codex opens in Terminal. The first time, macOS asks whether STAnnotator may control **Terminal**: click
     **OK** (or turn it on in **System Settings → Privacy & Security → Automation → STAnnotator → Terminal**).
   - **Windows**: Codex opens in a console window of its own.
4. Codex starts connected to the app and to the sample you are looking at; the app's tools are allowed for it. If
   Codex asks whether you trust the folder it opens in (`claude_workspace` in the data folder), choose **Yes**: the
   folder holds only the connection to the app.

Your Codex settings (`~/.codex/config.toml`) are not changed: the app gives Codex its connection when it starts it.

Working on a server, the app on your computer must be version 0.2.66 or later to open Codex (the box shows Codex
greyed out otherwise).

## 5. Common problems

| What you see | What to do |
|---|---|
| **About** says Codex **not found** | In a new terminal, `codex --version` must work. Then quit and restart STAnnotator. |
| Clicking **Agent** opens nothing (Mac) | Allow STAnnotator to control Terminal: **System Settings → Privacy & Security → Automation**. |
| "Reconnecting... waiting for network" in the Codex window | Check the model in `~/.codex/config.toml` (step 3), and that you are logged in (`codex login`). |
| A usage limit message in the Codex window | Wait until it resets, or use an account with more usage. Nothing is lost: click **Agent review** again afterwards. |
| "Running without the shared background server: command-line configuration overrides (-c ...) requires embedded mode" | Nothing to do: the app gives Codex its connection on the command line, so this window runs on its own instead of through Codex's shared background server. Everything works the same. |
| **Refine cell types** waits long | Look at the Codex window: it shows the error there or is still working. **Cancel** stops the agent. |

## What OpenAI sees

Codex works under your own account and OpenAI's terms. It receives what you write and what the app's tools return to
it: numbers, tables, the marker list, and figures of the tissue it asks for. The app does not upload your data
files; they stay in your data folder.

More: [Codex](https://developers.openai.com/codex) in OpenAI's documentation, and the
[STAnnotator user guide](GUIDE.md).
