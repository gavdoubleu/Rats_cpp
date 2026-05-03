---
name: Short help output preference
description: Keep --help output brief; just usage and an example, no full config docs
type: feedback
---

Keep `--help` output short: usage line, brief description of the argument, and an example invocation. Do NOT reproduce the full config file structure in help text.

**Why:** User explicitly rejected a verbose help block that mirrored the YAML schema.

**How to apply:** When adding CLI help text to any tool in this project, write 5–10 lines max and point to an example config rather than documenting every field inline.
