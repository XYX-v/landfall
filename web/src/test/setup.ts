import "@testing-library/jest-dom/vitest";

class ObserverStub {
  observe() {}
  unobserve() {}
  disconnect() {}
}

if (!("IntersectionObserver" in globalThis)) {
  Object.defineProperty(globalThis, "IntersectionObserver", { value: ObserverStub });
}
