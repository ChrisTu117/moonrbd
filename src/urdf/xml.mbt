// A small XML reader, enough for URDF: elements, attributes, comments,
// processing instructions and DOCTYPE. Text content is skipped, since
// URDF keeps all its data in attributes.

///|
/// An XML element with its attributes and child elements.
#derive(Debug)
pub(all) struct Element {
  name : String
  attrs : Map[String, String]
  children : Array[Element]
}

///|
/// Value of attribute `key`, if present.
pub fn Element::attr(self : Element, key : String) -> String? {
  self.attrs.get(key)
}

///|
/// First child element called `name`, if any.
pub fn Element::child(self : Element, name : String) -> Element? {
  for c in self.children {
    if c.name == name {
      return Some(c)
    }
  }
  None
}

///|
priv struct Reader {
  src : Array[Char]
  mut pos : Int32
}

///|
fn Reader::fail(self : Reader, msg : String) -> UrdfError {
  // Report a 1-based line number.
  let mut line = 1
  for i in 0..<self.pos.min(self.src.length()) {
    if self.src[i] == '\n' {
      line = line + 1
    }
  }
  XmlError("line \{line}: \{msg}")
}

///|
fn Reader::eof(self : Reader) -> Bool {
  self.pos >= self.src.length()
}

///|
fn Reader::peek(self : Reader) -> Char {
  self.src[self.pos]
}

///|
fn Reader::starts_with(self : Reader, s : String) -> Bool {
  let mut i = self.pos
  for c in s {
    if i >= self.src.length() || self.src[i] != c {
      return false
    }
    i = i + 1
  }
  true
}

///|
fn Reader::skip_past(self : Reader, s : String) -> Unit raise UrdfError {
  while !self.eof() {
    if self.starts_with(s) {
      self.pos = self.pos + s.length()
      return
    }
    self.pos = self.pos + 1
  }
  raise self.fail("missing '\{s}'")
}

///|
fn is_space(c : Char) -> Bool {
  c == ' ' || c == '\n' || c == '\t' || c == '\r'
}

///|
fn Reader::skip_space(self : Reader) -> Unit {
  while !self.eof() && is_space(self.peek()) {
    self.pos = self.pos + 1
  }
}

///|
fn is_name_char(c : Char) -> Bool {
  (c >= 'a' && c <= 'z') ||
  (c >= 'A' && c <= 'Z') ||
  (c >= '0' && c <= '9') ||
  c == '_' ||
  c == '-' ||
  c == '.' ||
  c == ':'
}

///|
fn Reader::name(self : Reader) -> String raise UrdfError {
  let start = self.pos
  while !self.eof() && is_name_char(self.peek()) {
    self.pos = self.pos + 1
  }
  if self.pos == start {
    raise self.fail("expected a name")
  }
  String::from_array(self.src[start:self.pos])
}

///|
/// Skip text, comments, processing instructions and DOCTYPE up to the next
/// element tag. Returns false at the end of input.
fn Reader::skip_misc(self : Reader) -> Bool raise UrdfError {
  while !self.eof() {
    if self.starts_with("<!--") {
      self.skip_past("-->")
    } else if self.starts_with("<?") {
      self.skip_past("?>")
    } else if self.starts_with("<!") {
      self.skip_past(">")
    } else if self.peek() == '<' {
      return true
    } else {
      self.pos = self.pos + 1
    }
  }
  false
}

///|
fn unescape(s : String) -> String {
  s
  .replace_all(old="&lt;", new="<")
  .replace_all(old="&gt;", new=">")
  .replace_all(old="&quot;", new="\"")
  .replace_all(old="&apos;", new="'")
  .replace_all(old="&amp;", new="&")
}

///|
/// Parse one element starting at '<'.
fn Reader::element(self : Reader) -> Element raise UrdfError {
  self.pos = self.pos + 1
  let name = self.name()
  let attrs : Map[String, String] = Map([])
  while true {
    self.skip_space()
    if self.eof() {
      raise self.fail("unterminated tag <\{name}>")
    }
    if self.starts_with("/>") {
      self.pos = self.pos + 2
      return { name, attrs, children: [], }
    }
    if self.peek() == '>' {
      self.pos = self.pos + 1
      break
    }
    let key = self.name()
    self.skip_space()
    if self.eof() || self.peek() != '=' {
      raise self.fail("expected '=' after attribute \{key}")
    }
    self.pos = self.pos + 1
    self.skip_space()
    if self.eof() || (self.peek() != '"' && self.peek() != '\'') {
      raise self.fail("expected a quoted value for attribute \{key}")
    }
    let quote = self.peek()
    self.pos = self.pos + 1
    let start = self.pos
    while !self.eof() && self.peek() != quote {
      self.pos = self.pos + 1
    }
    if self.eof() {
      raise self.fail("unterminated value of attribute \{key}")
    }
    attrs[key] = unescape(String::from_array(self.src[start:self.pos]))
    self.pos = self.pos + 1
  }
  let children = []
  while true {
    if !self.skip_misc() {
      raise self.fail("missing </\{name}>")
    }
    if self.starts_with("</") {
      self.pos = self.pos + 2
      let close = self.name()
      if close != name {
        raise self.fail("</\{close}> closes <\{name}>")
      }
      self.skip_space()
      if self.eof() || self.peek() != '>' {
        raise self.fail("expected '>'")
      }
      self.pos = self.pos + 1
      break
    }
    children.push(self.element())
  }
  { name, attrs, children, }
}

///|
/// Parse an XML document and return its root element.
pub fn parse_xml(text : String) -> Element raise UrdfError {
  let src = []
  for c in text {
    src.push(c)
  }
  let r : Reader = { src, pos: 0, }
  if !r.skip_misc() {
    raise r.fail("no root element")
  }
  let root = r.element()
  if r.skip_misc() {
    raise r.fail("content after the root element")
  }
  root
}
