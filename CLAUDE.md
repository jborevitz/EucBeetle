# Working in this repo

Justin runs many projects across many chats. Chats are temporary; this repo is the memory. Anything that exists only in a chat will be lost.

## Starting

1. Read `README.md`, then `STATUS.md` if it exists. If it does not, create it with the first finished piece of work.
2. Look at the open branches and pull requests. If another chat seems to be working on the same files, tell Justin before editing.
3. Work on your own branch, never directly on the default branch.

## While working

- Push after every finished piece of work, not at the end.
- Commit the assets too: images, data, scripts, and links to outside tools. Never commit passwords, keys or private data.
- Keep to this repo's topic. If a new idea belongs elsewhere, note it in `STATUS.md` with the repos it touches, and tell Justin.

## Warn Justin when the chat is getting long

If you can see how full the context is, use the real figure. If you cannot, use the signs, call them an estimate, and never invent a percentage. Give each warning once, at the top of your reply.

| Level | Signs | Say |
|---|---|---|
| 50% | First real piece of work finished, or several large files read | "About half full: pushing now" |
| 75% | A second topic has crept in, or many rounds of edits | "Getting long: pushed, `STATUS.md` updated, no new topics here" |
| 90% | Earlier messages were summarised, or you are unsure of an earlier decision | "PUSH AND HAND OFF NOW" |

## Handing off

Update `STATUS.md`, push, and give Justin one line to paste into a new chat. `STATUS.md` should say, in about a page:

- What is done, and what is half done and on which branch
- What is next
- Decisions made, and why
- Open questions for Justin
- Where the assets and outside links are

## This repo

- The website is in `docs/`. To change a species, edit `data/species.json` and run the scripts named in `README.md`; do not edit the data block inside the page.
- The photos belong to their iNaturalist observers. Read `NOTICE` before reusing or adding any.
