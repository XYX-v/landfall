export function Mark() {
  return (
    <svg className="mark" viewBox="0 0 24 24" aria-hidden="true">
      <rect x="3" y="18" width="18" height="3" rx="1" fill="var(--line-strong)" />
      <path fill="var(--accent)" d="M12 2.5c-2.7 0-4.8 2-4.8 4.6 0 3.4 4.8 8.6 4.8 8.6s4.8-5.2 4.8-8.6c0-2.6-2.1-4.6-4.8-4.6Z" />
      <circle cx="12" cy="7.1" r="1.7" fill="var(--accent-text)" />
    </svg>
  );
}
