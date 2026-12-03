import sprite from "./design/icons.svg?raw";

/** Names of the icons in the shared sprite (src/design/icons.svg). */
export type IconName =
  | "play" | "square" | "copy" | "check" | "pencil" | "trash-2" | "plus" | "x"
  | "arrow-up" | "arrow-down" | "chevron-down" | "chevron-right" | "ellipsis" | "menu"
  | "search" | "sun" | "moon" | "external-link" | "download" | "upload" | "refresh-cw"
  | "info" | "triangle-alert" | "circle-check" | "circle-x"
  | "file-text" | "folder-open" | "save" | "settings" | "book-open" | "package" | "database" | "terminal";

/**
 * Puts the sprite in the page once, so icons are referenced within the
 * document. A reference into a separate file does not resolve when the Studio
 * is opened from disk by the desktop shell.
 */
export function installIcons(target: Document = document) {
  if (target.getElementById("bl-icons")) return;
  const holder = target.createElement("div");
  holder.id = "bl-icons";
  holder.hidden = true;
  holder.innerHTML = sprite;
  target.body.prepend(holder);
}

/** A decorative icon. The control it sits in carries the label. */
export function Icon({ name }: { name: IconName }) {
  return <svg className="bl-icon" aria-hidden="true" focusable="false"><use href={`#bl-icon-${name}`} /></svg>;
}
