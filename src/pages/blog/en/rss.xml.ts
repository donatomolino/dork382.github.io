import { buildBlogFeed } from "~/lib/blog-rss";
export const prerender = true;
export const GET = () => buildBlogFeed("en");
