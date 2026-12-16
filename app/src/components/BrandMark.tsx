export function BrandMark({ size = 28 }: { size?: number }) {
  return (
    <svg className="brand-mark" viewBox="0 0 32 32" width={size} height={size} aria-hidden="true">
      <rect width="32" height="32" rx="8" fill="currentColor" opacity="0.12" />
      <path
        d="M16 5.2c-3.4 0-6.2 2.7-6.2 6.1 0 4.6 6.2 14.5 6.2 14.5s6.2-9.9 6.2-14.5c0-3.4-2.8-6.1-6.2-6.1z"
        fill="#5eead4"
      />
      <circle cx="16" cy="11.1" r="2.2" fill="#08201c" />
    </svg>
  );
}
