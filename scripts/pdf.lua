-- Pandoc filter for the PDF build.
--
-- Metadata (set by scripts/build_pdf.sh):
--   seqhash-docs      ordered list of document names (SPEC, SECURITY, ...)
--   seqhash-docdir    directory holding <name>.md (default "docs")
--   seqhash-combined  "true" when all documents are concatenated into one PDF
--   seqhash-self      name of the document being built (standalone mode)
--
-- Behaviour:
--  * Each document's display name is its first heading with the shared
--    "<series title>: " prefix removed (read from the .md files, not hardcoded).
--  * Mentions of a sibling document -- markdown links (with optional #anchor),
--    inline code `NAME.md`, and bare text NAME.md -- are rendered by name.
--    Combined: an internal link to that document (or its subsection).
--    Standalone: plain text "Name (NAME.md)" for documents not in the PDF.
--  * Combined: level-1 headings get id doc-<name> and are preceded by a page
--    break; other heading ids are namespaced <name>--<id> so anchors resolve
--    to the right document.
--  * Other relative links (history/..., ../attacks/...) cannot resolve in a
--    PDF and are replaced by their text.

local stringify = pandoc.utils.stringify
local SECT = "\194\167"            -- "§" in UTF-8
local READ_FMT = "gfm+tex_math_dollars"

local function words(s)
  local out = pandoc.Inlines{}
  for w in s:gmatch("%S+") do
    if #out > 0 then out:insert(pandoc.Space()) end
    out:insert(pandoc.Str(w))
  end
  return out
end

local function load_info(names, docdir)
  local info = {}
  for _, name in ipairs(names) do
    local f = assert(io.open(docdir .. "/" .. name .. ".md", "r"))
    local d = pandoc.read(f:read("a"), READ_FMT); f:close()
    local rec = { ids = {}, order = {}, title = name }
    for _, b in ipairs(d.blocks) do
      if b.t == "Header" then
        local text = stringify(b.content)
        if b.level == 1 and rec.title == name then
          rec.title = text:match("^.-:%s+(.+)$") or text
        end
        rec.ids[b.identifier] = text
        rec.order[#rec.order + 1] = b.identifier
      end
    end
    info[name] = rec
  end
  return info
end

function Pandoc(doc)
  local m = doc.meta
  local combined = m["seqhash-combined"] and stringify(m["seqhash-combined"]) == "true"
  local docdir = m["seqhash-docdir"] and stringify(m["seqhash-docdir"]) or "docs"
  local self = m["seqhash-self"] and stringify(m["seqhash-self"]) or nil
  local names = {}
  for _, d in ipairs(m["seqhash-docs"] or {}) do names[#names + 1] = stringify(d) end
  local info = load_info(names, docdir)

  local function anchor(name, frag)
    if frag and frag ~= "" and info[name].ids[frag] then
      return name:lower() .. "--" .. frag
    end
    return "doc-" .. name:lower()
  end

  -- display text for a mention of NAME (optionally NAME.md#frag)
  local function label(name, frag)
    local t = info[name].title
    local sub = frag and frag ~= "" and info[name].ids[frag]
    if sub then
      local num = sub:match("^(%d[%d.]*)%.?%s")
      t = num and (t .. " " .. SECT .. num:gsub("%.$", "")) or (t .. ", \u{201C}" .. sub .. "\u{201D}")
    end
    return t
  end

  local function present(name) return combined or name == self end

  -- inlines for a mention (used for code, bare text, and filename-text links)
  local function mention(name, frag)
    if combined then
      return pandoc.Inlines{ pandoc.Link(words(label(name, frag)), "#" .. anchor(name, frag)) }
    elseif name == self then
      return words(label(name, frag))
    end
    local out = words(label(name, frag))
    out:insert(pandoc.Space())
    out:insert(pandoc.Span({ pandoc.Str("(" .. name .. ".md)") }, { class = "seqhash-file" }))
    return out
  end

  -- standalone: "Name (NAME.md) §3" reads badly; move "(NAME.md)" after the § ref
  local fix_order = {
    Inlines = function(xs)
      local i = 1
      while i <= #xs do
        local x = xs[i]
        if x.t == "Span" and x.classes:includes("seqhash-file") then
          local nxt = xs[i + 2]
          if xs[i + 1] and xs[i + 1].t == "Space" and nxt and nxt.t == "Str" and nxt.text:sub(1, #SECT) == SECT then
            local sect, rest = nxt.text:match("^(" .. SECT .. "[%d.]*%d)(.*)$")
            if sect then
              xs[i] = pandoc.Str(sect); xs[i + 2] = pandoc.Str(stringify(x) .. rest)
            end
          end
          if xs[i].t == "Span" then xs[i] = x.content[1] end
        end
        i = i + 1
      end
      return xs
    end,
  }

  local function parse_ref(s)       -- "NAME.md" or "NAME.md#frag" -> name, frag
    local name, frag = s:match("^(%u+)%.md#?([%w_-]*)$")
    if name and info[name] then return name, frag end
  end

  local cur = nil                   -- document currently being walked (combined)

  -- one top-down pass: a Link handler returns (result, false) so the text it
  -- produced is not rewritten again by the Str/Code handlers.
  local link_fn = function(l)
    local t = l.target
    if t:match("^%a[%w+.-]*:") then return nil end                 -- external
    if t:match("^#") then                                          -- in-page
      if combined and cur and info[cur].ids[t:sub(2)] then l.target = "#" .. cur:lower() .. "--" .. t:sub(2) end
      return l
    end
    local name, frag = parse_ref(t)
    if not name then return l.content end                          -- other relative file
    local text = stringify(l.content)
    local is_filename = text:match("^%s*(%u+)%.md") ~= nil
    -- "SPEC §5" / "SECURITY §5.3": same resolution as a filename link.
    local is_short = text:match("^%s*" .. name .. "%s*" .. SECT .. "[%d.]+%s*$") ~= nil
    local rewrite = is_filename or is_short
    if combined then
      local content = rewrite and words(label(name, frag)) or l.content
      return pandoc.Link(content, "#" .. anchor(name, frag))
    end
    if rewrite then return mention(name, frag) end
    if present(name) then return l.content end
    local out = pandoc.Inlines(l.content)
    out:insert(pandoc.Space())
    out:extend(words("(" .. label(name, frag) .. ", " .. name .. ".md)"))
    return out
  end

  local pass = {
    traverse = "topdown",
    Link = function(l) return link_fn(l), false end,
    Code = function(c)
      local name, frag = parse_ref(c.text)
      if name then return mention(name, frag), false end
    end,
    Str = function(s)
      local pre, name, post = s.text:match("^(.-)(%u+)%.md(.*)$")
      if not (name and info[name]) then return nil end
      if pre:match("[%w/]$") then return nil end                     -- part of a path
      local frag = post:match("^#([%w_-]+)")
      if frag then post = post:sub(#frag + 2) end
      if pre:sub(-#SECT) == SECT then pre = pre:sub(1, -#SECT - 1) end  -- "§NAME.md"
      local out = pandoc.Inlines{}
      if pre ~= "" then out:insert(pandoc.Str(pre)) end
      out:extend(mention(name, frag))
      if post ~= "" then out:insert(pandoc.Str(post)) end
      return out, false
    end,
  }

  local h1, hk = 0, 0
  local blocks = pandoc.Blocks{}
  for _, b in ipairs(doc.blocks) do
    if combined and b.t == "Header" then
      if b.level == 1 then
        h1 = h1 + 1; hk = 0
        cur = names[h1]
        blocks:insert(pandoc.RawBlock("typst", "#pagebreak(weak: true)"))
      end
      if cur then
        hk = hk + 1
        local local_id = info[cur].order[hk]
        b.identifier = (b.level == 1) and ("doc-" .. cur:lower()) or (cur:lower() .. "--" .. (local_id or b.identifier))
      end
    elseif not combined then
      cur = self
    end
    blocks:extend(pandoc.Blocks{ b }:walk(pass))
  end
  doc.blocks = combined and blocks or blocks:walk(fix_order)
  return doc
end
