(() => {
  'use strict';

  const properties = {
    fontFamily: 'Font', fontSize: 'Font size', fontWeight: 'Font weight', fontStyle: 'Italic',
    textDecorationLine: 'Underline / strikethrough', textTransform: 'Capitalization',
    fontVariant: 'Small caps', whiteSpace: 'Text wrapping',
    lineHeight: 'Line spacing', letterSpacing: 'Letter spacing',
    color: 'Text color', backgroundColor: 'Background',
    textAlign: 'Alignment', padding: 'Inside spacing', margin: 'Outside spacing',
    gap: 'Gap between items', width: 'Width', maxWidth: 'Maximum width',
    height: 'Height', minHeight: 'Minimum height', borderRadius: 'Corner radius',
    borderWidth: 'Border width', borderStyle: 'Border style', borderColor: 'Border color',
    boxShadow: 'Shadow', opacity: 'Opacity', rotate: 'Rotation', zIndex: 'Layer order',
    objectFit: 'Image fit', objectPosition: 'Image position',
    translate: 'Offset (horizontal vertical)'
  };
  const imagePattern = /^data:image\/(png|jpeg|webp|gif);base64,[A-Za-z0-9+/=]+$/;
  const ignored = '.page-editor, script, style, noscript, option, input, textarea, select, canvas, svg, table.dataTable';
  const originalText = new WeakMap();
  const baseline = new WeakMap();
  const undo = [];
  const redo = [];
  const fonts = ['Inter', 'Arial', 'Helvetica', 'Verdana', 'Trebuchet MS', 'Tahoma',
    'Georgia', 'Times New Roman', 'Palatino', 'Garamond', 'Courier New', 'Menlo',
    'Avenir', 'system-ui', 'sans-serif', 'serif', 'monospace'];
  const presets = {
    fontFamily: fonts, fontSize: [12,14,16,18,20,24,28,32,36,40,48,56,64,72,96].map(n => n + 'px'),
    fontWeight: ['300','400','500','600','700','800','900'],
    fontStyle: ['normal','italic'], textDecorationLine: ['none','underline','line-through','overline'],
    textAlign: ['left','center','right','justify'],
    textTransform: ['none','uppercase','lowercase','capitalize'],
    fontVariant: ['normal','small-caps'], whiteSpace: ['normal','pre-wrap','nowrap'],
    lineHeight: ['1','1.15','1.25','1.5','1.75','2'],
    borderStyle: ['none','solid','dashed','dotted','double'],
    opacity: ['0.25','0.5','0.75','1'], objectFit: ['contain','cover','fill','scale-down'],
    rotate: ['0deg','15deg','45deg','90deg','180deg']
  };
  const customKinds = {text: ['p','Double-click to edit'], heading: ['h2','New heading'],
    shape: ['div','Shape'], line: ['hr',''], image: ['figure','Select Image to upload']};
  let edits = {};
  let target = null;
  let key = '';
  let editing = false;
  let editor;
  let format;
  let formatValue;
  let suggestions;
  let resizeHandle;
  let handle;
  let draft = null;
  let removeButton;
  let showDeleted;
  let feedback;
  let imageUpload = false;
  let drag = null;

  function locate(element) {
    const steps = [];
    for (let current = element; current && current !== document.body; current = current.parentElement) {
      if (current.id && !/^tab-\d/.test(current.id)) {
        return ['#' + CSS.escape(current.id), ...steps].join(' > ');
      }
      if (current.matches('.tab-pane') && current.dataset.value) {
        return ['.tab-pane[data-value="' + CSS.escape(current.dataset.value) + '"]', ...steps].join(' > ');
      }
      const order = Array.from(current.parentElement.children).indexOf(current);
      steps.unshift(current.localName + ':nth-child(' + (order + 1) + ')');
    }
    return ['body', ...steps].join(' > ');
  }

  function textNodes(element) {
    const previous = originalText.get(element) || [];
    const nodes = Array.from(element.childNodes).filter(node =>
      node.nodeType === Node.TEXT_NODE && (node.textContent.trim() || previous.includes(node)));
    originalText.set(element, nodes);
    return nodes;
  }

  function remember() {
    const state = JSON.stringify(edits);
    if (undo[undo.length - 1] !== state) {
      undo.push(state);
      if (undo.length > 15) undo.shift();
    }
    redo.length = 0;
  }

  function undoRedo(from, to) {
    finishText();
    if (!from.length) return;
    to.push(JSON.stringify(edits));
    const next = JSON.parse(from.pop());
    for (const selector of Object.keys(edits)) {
      if (selector.startsWith('@')) continue;
      let element;
      try { element = document.querySelector(selector); } catch { continue; }
      const original = element && baseline.get(element);
      if (!original) continue;
      original.nodes.forEach((value, node) => { if (node.parentNode === element) node.textContent = value; });
      for (const [prop, value] of Object.entries(original.style)) element.style[prop] = value;
      element.classList.remove('page-edit-deleted');
      element.querySelector(':scope > .page-custom-icon')?.remove();
      element.querySelector(':scope > .page-custom-image')?.remove();
      if (original.src !== undefined) {
        if (original.src === null) element.removeAttribute('src');
        else element.setAttribute('src', original.src);
      }
    }
    edits = next;
    applyPage();
    if (target && !target.isConnected) {
      target = null;
      key = '';
    }
    syncFormat();
    updateDeleteButton();
    positionHandle();
  }

  function renderAddedElements() {
    const elements = edits['@elements'] || {};
    for (const existing of document.querySelectorAll('[data-page-added]')) {
      if (!Object.hasOwn(elements, existing.id)) existing.remove();
    }
    for (const [id, item] of Object.entries(elements)) {
      if (!/^page-added-[a-z0-9-]+$/.test(id) || !Object.hasOwn(customKinds, item?.kind) ||
          typeof item.container !== 'string') continue;
      if (document.getElementById(id)) continue;
      let container;
      try { container = document.querySelector(item.container); } catch { continue; }
      if (!container || container.closest(ignored)) continue;
      const [tag, text] = customKinds[item.kind];
      const element = document.createElement(tag);
      element.id = id;
      element.dataset.pageAdded = item.kind;
      element.textContent = typeof item.text === 'string' ? item.text : text;
      container.append(element);
    }
  }

  function addElement(kind, copy = false) {
    if (!Object.hasOwn(customKinds, kind)) return;
    finishText();
    const container = target?.closest('.tab-pane') ||
      document.querySelector('.tab-pane.active, main, .editable-home');
    if (!container) {
      feedback.textContent = 'Open the page where you want to add the element.';
      return;
    }
    remember();
    const id = 'page-added-' + Date.now().toString(36) + '-' + Math.random().toString(36).slice(2, 8);
    const text = copy && target ? target.textContent : undefined;
    (edits['@elements'] ||= {})[id] = {container: locate(container), kind, text};
    if (copy && target) {
      const original = edits[key];
      const tag = customKinds[kind][0];
      edits['#' + id] = {tag, text: [], style: {...original?.style},
        image: original?.image || (target.matches('img') && imagePattern.test(target.src) ? target.src : undefined)};
    }
    applyPage();
    const element = document.getElementById(id);
    if (!element) return;
    element.scrollIntoView?.({block: 'nearest'});
    select(element);
  }

  function apply(element, patch) {
    if (!patch || typeof patch !== 'object') return;
    let original = baseline.get(element);
    if (!original) {
      original = {style: {}, nodes: new Map(), src: element.matches('img') ? element.getAttribute('src') : undefined};
      baseline.set(element, original);
    }
    element.classList.toggle('page-edit-deleted', patch.deleted === true);
    if (draft?.element !== element && Array.isArray(patch.text)) {
      textNodes(element).forEach((node, i) => {
        if (typeof patch.text[i] === 'string' && node.textContent !== patch.text[i]) {
          if (!original.nodes.has(node)) original.nodes.set(node, node.textContent);
          node.textContent = patch.text[i];
        }
      });
    }
    for (const [property, value] of Object.entries(patch.style || {})) {
      if (Object.hasOwn(properties, property) && typeof value === 'string' &&
          (value === '' || CSS.supports(property.replace(/[A-Z]/g, c => '-' + c.toLowerCase()), value)) &&
          element.style[property] !== value) {
        if (!Object.hasOwn(original.style, property)) original.style[property] = element.style[property];
        element.style[property] = value;
      }
    }
    if (typeof patch.icon === 'string' && !element.matches('img, br, hr')) {
      let icon = element.querySelector(':scope > .page-custom-icon');
      if (!icon && patch.icon) {
        icon = document.createElement('span');
        icon.className = 'page-custom-icon';
        icon.setAttribute('aria-hidden', 'true');
        element.append(icon);
      }
      if (icon && icon.textContent !== patch.icon) icon.textContent = patch.icon;
    }
    if (typeof patch.image === 'string' && imagePattern.test(patch.image)) {
      const img = element.matches('img') ? element : element.querySelector(':scope > .page-custom-image');
      if (img && img.getAttribute('src') !== patch.image) img.src = patch.image;
      if (!img) {
        const added = document.createElement('img');
        added.className = 'page-custom-image';
        added.alt = '';
        added.src = patch.image;
        element.append(added);
      }
    }
  }

  function applyPage() {
    renderAddedElements();
    for (const [selector, patch] of Object.entries(edits)) {
      if (!patch || typeof patch !== 'object') continue;
      let element;
      try { element = document.querySelector(selector); } catch { continue; }
      if (element && element.localName === patch.tag && !element.closest(ignored)) apply(element, patch);
    }
  }

  function selectedPatch() {
    return edits[key] ||= {tag: target.localName, text: [], style: {}};
  }

  function positionHandle() {
    if (!editing || !target?.isConnected || target === document.body ||
        !target.getClientRects().length) {
      handle.hidden = true;
      resizeHandle.hidden = true;
      return;
    }
    const rect = target.getBoundingClientRect();
    handle.style.left = Math.max(2, rect.left) + 'px';
    handle.style.top = Math.max(2, rect.top - 24) + 'px';
    handle.hidden = false;
    resizeHandle.style.left = Math.max(2, rect.right - 12) + 'px';
    resizeHandle.style.top = Math.max(2, rect.bottom - 12) + 'px';
    resizeHandle.hidden = false;
  }

  function finishText(cancel = false) {
    if (!draft) return;
    const {element, span, node, index, patch} = draft;
    draft = null;
    if (!span.isConnected) return;
    const value = cancel ? node.textContent : span.innerText ?? span.textContent;
    if (!cancel && value !== node.textContent) {
      remember();
      if (!baseline.has(element)) baseline.set(element, {style: {}, nodes: new Map()});
      const original = baseline.get(element);
      if (!original.nodes.has(node)) original.nodes.set(node, node.textContent);
      node.textContent = value;
      patch.text[index] = value;
    }
    span.replaceWith(node);
    positionHandle();
  }

  function startText(event, element) {
    if (draft?.span.contains(event.target)) return;
    const nodes = textNodes(element);
    if (!nodes.length) return;
    select(element);
    const caret = document.caretPositionFromPoint?.(event.clientX, event.clientY)?.offsetNode ||
      document.caretRangeFromPoint?.(event.clientX, event.clientY)?.startContainer;
    const index = Math.max(0, nodes.indexOf(caret));
    const node = nodes[index];
    const span = document.createElement('span');
    span.className = 'page-edit-text';
    span.setAttribute('contenteditable', 'plaintext-only');
    span.setAttribute('role', 'textbox');
    span.setAttribute('aria-label', 'Edit text in place');
    span.style.whiteSpace = 'pre-wrap';
    span.textContent = node.textContent;
    draft = {element, span, node, index, patch: selectedPatch()};
    node.replaceWith(span);
    span.addEventListener('blur', () => finishText());
    span.addEventListener('keydown', event => {
      event.stopPropagation();
      if (event.key === 'Escape' || event.key === 'Enter' && !event.shiftKey) {
        event.preventDefault();
        finishText(event.key === 'Escape');
      }
    });
    span.focus();
    const range = document.createRange();
    range.selectNodeContents(span);
    range.collapse(false);
    const selection = window.getSelection();
    selection.removeAllRanges();
    selection.addRange(range);
  }

  function syncFormat() {
    const property = format.value;
    const patch = edits[key];
    suggestions.replaceChildren(...(presets[property] || []).map(value => new Option(value)));
    formatValue.hidden = !property || !target;
    if (formatValue.hidden) return;
    formatValue.setAttribute('aria-label', property === 'icon' ? 'Icon' : properties[property]);
    formatValue.placeholder = property === 'icon' ? 'Symbol or emoji' : getComputedStyle(target)[property];
    formatValue.value = property === 'icon' ? patch?.icon || '' : patch?.style[property] || '';
  }

  function canDelete(element) {
    return element && !element.matches('html, body, .tab-pane, .tab-content');
  }

  function updateDeleteButton() {
    removeButton.disabled = !canDelete(target);
    removeButton.textContent = edits[key]?.deleted ? 'Restore' : 'Delete';
  }

  function toggleDeleted() {
    if (!canDelete(target)) return;
    finishText();
    remember();
    const patch = selectedPatch();
    patch.deleted = !patch.deleted;
    apply(target, patch);
    if (patch.deleted && !document.body.classList.contains('page-edit-show-deleted')) {
      target.classList.remove('page-edit-selected');
      target = null;
      key = '';
      syncFormat();
    }
    updateDeleteButton();
    positionHandle();
    feedback.textContent = patch.deleted ? 'Deleted. Use Show deleted to restore it.' : 'Element restored.';
  }

  function select(element) {
    if (target !== element) {
      finishText();
      target?.classList.remove('page-edit-selected');
      target = element;
      key = locate(element);
    }
    if (target !== document.body) target.classList.add('page-edit-selected');
    updateDeleteButton();
    syncFormat();
    positionHandle();
  }

  function moveStart(event) {
    if (!target || event.button !== 0) return;
    finishText();
    remember();
    const rect = target.getBoundingClientRect();
    const current = (getComputedStyle(target).translate || '').split(' ').map(parseFloat);
    drag = {element: target, patch: selectedPatch(), resize: event.currentTarget === resizeHandle,
      width: rect.width, height: rect.height, x: event.clientX, y: event.clientY,
      left: current[0] || 0, top: current[1] || 0};
    event.currentTarget.setPointerCapture?.(event.pointerId);
    event.preventDefault();
  }

  function makeEditor() {
    editor = document.createElement('aside');
    editor.className = 'page-editor';
    editor.setAttribute('aria-label', 'Website editor');
    document.body.append(editor);
    const bar = document.createElement('div');
    bar.className = 'page-editor-toolbar';
    editor.append(bar);
    const button = (label, click, editOnly = true) => {
      const node = document.createElement('button');
      node.type = 'button';
      node.textContent = label;
      if (editOnly) node.className = 'page-editor-control';
      node.addEventListener('click', click);
      bar.append(node);
      return node;
    };
    const toggle = button('Edit page', () => {
      finishText();
      editing = !editing;
      toggle.textContent = editing ? 'Done' : 'Edit page';
      editor.classList.toggle('is-editing', editing);
      if (!editing) {
        target?.classList.remove('page-edit-selected');
        target = null;
        key = '';
        document.body.classList.remove('page-edit-show-deleted');
        showDeleted.textContent = 'Show deleted';
        updateDeleteButton();
      }
      positionHandle();
    }, false);
    const add = document.createElement('select');
    add.className = 'page-editor-control';
    add.setAttribute('aria-label', 'Add element');
    add.add(new Option('Add', ''));
    for (const [kind, label] of Object.entries({text:'Text box', heading:'Heading', image:'Image block', shape:'Shape', line:'Line'})) {
      add.add(new Option(label, kind));
    }
    add.addEventListener('change', () => { if (add.value) addElement(add.value); add.value = ''; });
    bar.append(add);
    button('Duplicate', () => {
      if (!target || target === document.body || target.matches('input, select, textarea, button, a')) return;
      addElement(target.dataset.pageAdded || (target.matches('img') ? 'image' : target.matches('h1,h2,h3,h4') ? 'heading' : 'text'), true);
    });
    button('Parent', () => {
      if (target?.parentElement && target !== document.body) select(target.parentElement);
    });
    button('Undo', () => undoRedo(undo, redo));
    button('Redo', () => undoRedo(redo, undo));
    button('Page style', () => select(document.body));
    format = document.createElement('select');
    format.className = 'page-editor-control';
    format.setAttribute('aria-label', 'Format selected element');
    format.add(new Option('Format', ''));
    for (const [group, names] of Object.entries({
      Typography: ['fontFamily','fontSize','fontWeight','fontStyle','textDecorationLine','fontVariant','textTransform','textAlign','whiteSpace','lineHeight','letterSpacing'],
      Appearance: ['color','backgroundColor','borderColor','borderWidth','borderStyle','borderRadius','boxShadow','opacity','icon'],
      Layout: ['padding','margin','gap','width','maxWidth','height','minHeight','translate','rotate','zIndex'],
      Image: ['objectFit','objectPosition']
    })) {
      const options = document.createElement('optgroup');
      options.label = group;
      for (const property of names) options.append(new Option(properties[property] || 'Icon', property));
      format.append(options);
    }
    format.addEventListener('change', syncFormat);
    formatValue = document.createElement('input');
    formatValue.className = 'page-editor-control';
    formatValue.hidden = true;
    suggestions = document.createElement('datalist');
    suggestions.id = 'page-editor-presets';
    formatValue.setAttribute('list', suggestions.id);
    formatValue.addEventListener('focus', remember);
    editor.append(suggestions);
    formatValue.addEventListener('input', () => {
      if (!target || !format.value) return;
      const property = format.value;
      const value = formatValue.value;
      const patch = selectedPatch();
      if (property === 'icon') patch.icon = value;
      else {
        const cssProperty = property.replace(/[A-Z]/g, c => '-' + c.toLowerCase());
        if (value && !CSS.supports(cssProperty, value)) return;
        patch.style[property] = value;
      }
      apply(target, patch);
      positionHandle();
    });
    bar.append(format, formatValue);
    const colorPicker = document.createElement('input');
    colorPicker.type = 'color';
    colorPicker.className = 'page-editor-control page-editor-color';
    colorPicker.title = 'Pick a color for the selected element';
    colorPicker.setAttribute('aria-label', 'Pick color');
    colorPicker.addEventListener('focus', remember);
    colorPicker.addEventListener('input', () => {
      if (!target) return;
      if (!['color', 'backgroundColor', 'borderColor'].includes(format.value)) format.value = 'color';
      formatValue.value = colorPicker.value;
      formatValue.dispatchEvent(new Event('input'));
    });
    bar.append(colorPicker);
    const imageInput = document.createElement('input');
    imageInput.type = 'file';
    imageInput.hidden = true;
    imageInput.accept = 'image/png,image/jpeg,image/webp,image/gif';
    editor.append(imageInput);
    let imageTarget;
    button('Image', () => {
      if (!target?.matches('img, div, section, figure, a, span') ||
          target.matches('.shiny-input-container')) {
        feedback.textContent = 'Select an image or a container first.';
        return;
      }
      imageTarget = {element: target, selector: key};
      imageInput.click();
    });
    imageInput.addEventListener('change', () => {
      const file = imageInput.files[0];
      imageInput.value = '';
      if (!file || !imageTarget) return;
      if (file.size > 3 * 1024 * 1024) {
        feedback.textContent = 'Choose an image under 3 MB.';
        return;
      }
      const {element, selector} = imageTarget;
      const reader = new FileReader();
      imageUpload = true;
      reader.addEventListener('loadend', () => {
        imageUpload = false;
        if (typeof reader.result !== 'string' || !imagePattern.test(reader.result)) {
          feedback.textContent = 'Choose a PNG, JPEG, WebP, or GIF image.';
          return;
        }
        remember();
        const patch = edits[selector] ||= {tag: element.localName, text: [], style: {}};
        patch.image = reader.result;
        apply(element, patch);
        positionHandle();
      });
      reader.readAsDataURL(file);
    });
    removeButton = button('Delete', toggleDeleted);
    removeButton.disabled = true;
    showDeleted = button('Show deleted', () => {
      const showing = document.body.classList.toggle('page-edit-show-deleted');
      showDeleted.textContent = showing ? 'Hide deleted' : 'Show deleted';
      if (!showing && edits[key]?.deleted) {
        target?.classList.remove('page-edit-selected');
        target = null;
        key = '';
        syncFormat();
        updateDeleteButton();
      }
      positionHandle();
    });
    button('Save', () => {
      if (imageUpload) return;
      finishText();
      feedback.textContent = 'Saving…';
      Shiny.setInputValue('save_page_edits', JSON.stringify(edits), {priority: 'event'});
    });
    button('Discard', () => window.location.reload());
    feedback = document.createElement('div');
    feedback.setAttribute('role', 'status');
    feedback.textContent = 'Double-click text to type. Drag the handle to move.';
    editor.append(feedback);
    handle = document.createElement('button');
    handle.type = 'button';
    handle.className = 'page-editor page-editor-handle';
    handle.hidden = true;
    handle.textContent = '✥';
    handle.title = 'Drag to move';
    handle.setAttribute('aria-label', 'Drag to move selected element');
    document.body.append(handle);
    resizeHandle = document.createElement('button');
    resizeHandle.type = 'button';
    resizeHandle.className = 'page-editor page-editor-handle page-editor-resize';
    resizeHandle.hidden = true;
    resizeHandle.title = 'Drag to resize';
    resizeHandle.setAttribute('aria-label', 'Resize selected element');
    resizeHandle.textContent = '⤡';
    document.body.append(resizeHandle);
    const dragMove = event => {
      if (!drag) return;
      const x = Math.round(drag.left + event.clientX - drag.x);
      const y = Math.round(drag.top + event.clientY - drag.y);
      if (drag.resize) {
        drag.patch.style.width = Math.max(12, Math.round(drag.width + event.clientX - drag.x)) + 'px';
        drag.patch.style.height = Math.max(12, Math.round(drag.height + event.clientY - drag.y)) + 'px';
      } else drag.patch.style.translate = x + 'px ' + y + 'px';
      apply(drag.element, drag.patch);
      positionHandle();
    };
    const stopDrag = () => { drag = null; syncFormat(); };
    for (const grip of [handle, resizeHandle]) {
      grip.addEventListener('pointerdown', moveStart);
      grip.addEventListener('pointermove', dragMove);
      grip.addEventListener('pointerup', stopDrag);
      grip.addEventListener('pointercancel', stopDrag);
    }
    window.addEventListener('resize', positionHandle);
    window.addEventListener('scroll', positionHandle, true);

    const pageClick = event => {
      if (!editing || !(event.target instanceof HTMLElement) || event.target.closest(ignored)) return;
      if (draft?.span.contains(event.target)) {
        event.stopImmediatePropagation();
        return;
      }
      if (event.target.closest('.navbar .nav-link') && !event.altKey) {
        finishText();
        target?.classList.remove('page-edit-selected');
        target = null;
        key = '';
        syncFormat();
        updateDeleteButton();
        positionHandle();
        return;
      }
      event.preventDefault();
      event.stopImmediatePropagation();
      const decoration = event.target.closest('.page-custom-icon, .page-custom-image');
      const element = decoration ? decoration.parentElement : event.target;
      if (event.type === 'dblclick') startText(event, element);
      else select(element);
    };
    document.addEventListener('keydown', event => {
      if (!editing || draft ||
          (event.target instanceof HTMLElement &&
           (event.target.matches('input, textarea, select') || event.target.isContentEditable))) return;
      if (event.key === 'Delete' && canDelete(target)) {
        event.preventDefault();
        toggleDeleted();
      } else if ((event.metaKey || event.ctrlKey) && ['z','y'].includes(event.key.toLowerCase())) {
        event.preventDefault();
        if (event.shiftKey || event.key.toLowerCase() === 'y') undoRedo(redo, undo);
        else undoRedo(undo, redo);
      }
    });
    for (const type of ['click', 'dblclick']) document.addEventListener(type, pageClick, true);
  }

  function initialize() {
    Shiny.addCustomMessageHandler('page-edits', value => {
      try { edits = JSON.parse(value); } catch { edits = {}; }
      applyPage();
    });
    Shiny.addCustomMessageHandler('page-editor-status', message => {
      if (feedback) feedback.textContent = message;
    });
    if (document.querySelector('meta[name="pathwaystager-page-editor"]')) makeEditor();
    let scheduled = false;
    new MutationObserver(() => {
      if (scheduled) return;
      scheduled = true;
      requestAnimationFrame(() => { scheduled = false; applyPage(); if (editor) positionHandle(); });
    }).observe(document.body, { childList: true, subtree: true });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', initialize);
  else initialize();
})();
