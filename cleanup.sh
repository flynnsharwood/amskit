#!/usr/bin/env bash
# Run when you leave the lab PC (after the submission, after /logout in Claude Code). Asks first.
cd "$HOME" || exit 1
L=(amskit amskit_files .claude .claude.json .local/bin/claude .local/share/claude .local/state/claude .cache/claude .cache/claude-cli-nodejs)
echo "Will delete (only what exists):"; for f in "${L[@]}"; do [ -e "$f" ] && echo "  ~/$f"; done
echo "plus the amskit lines in ~/.bashrc. NOT deleted: ~/micromamba (big; delete by hand if you installed it), your answer folder."
echo "If Claude Code was on this PC before you, answer no and delete ~/amskit by hand."
read -r -p "Submission sent, delete all this? Type yes: " a </dev/tty || exit 1
[ "$a" = yes ] || { echo "nothing deleted"; exit 0; }
sed -i '/^# amskit env$/,/^# amskit env end$/d' .bashrc; rm -rf -- "${L[@]}"
echo "done. Browser: sign out of claude.ai / Google / mail, clear history."
