-- Pandoc filter for the PDF build.
--  * combined mode (metadata seqhash-combined=true): the Nth level-1 heading gets
--    id doc-<name> (order given by metadata seqhash-docs), and links to those .md
--    files become internal links. A page break precedes each level-1 heading.
--  * relative links that cannot resolve inside a PDF are replaced by their text.
local combined = false
local docs = {}

local function meta(m)
  combined = m["seqhash-combined"] and pandoc.utils.stringify(m["seqhash-combined"]) == "true"
  if m["seqhash-docs"] then
    for _, d in ipairs(m["seqhash-docs"]) do docs[#docs + 1] = pandoc.utils.stringify(d) end
  end
end

local h1 = 0
local function header(h)
  if combined and h.level == 1 then
    h1 = h1 + 1
    if docs[h1] then h.identifier = "doc-" .. docs[h1]:lower() end
    -- each document starts on a new page (this also ends the TOC page)
    return { pandoc.RawBlock("typst", "#pagebreak(weak: true)"), h }
  end
end

local function link(l)
  local t = l.target
  if t:match("^%a[%w+.-]*:") or t:match("^#") then return nil end   -- external or in-page
  local name, frag = t:match("^([%w_-]+)%.md#?(.*)$")
  if combined and name then
    for _, d in ipairs(docs) do
      if d == name then
        l.target = (frag ~= "" and ("#" .. frag)) or ("#doc-" .. name:lower())
        return l
      end
    end
  end
  return l.content     -- unresolvable in a PDF: keep the text only
end

return {
  { Meta = meta },
  { Header = header },
  { Link = link },
}
